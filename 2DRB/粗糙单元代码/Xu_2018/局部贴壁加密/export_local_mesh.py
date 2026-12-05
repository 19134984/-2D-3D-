"""直接连接求解器的实际格点，生成节点式两层网格及真实重叠格线。"""

from __future__ import annotations

import re
import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

HERE = Path(__file__).resolve().parent
XU = HERE.parent
SOURCE = HERE / "2DRBXu2018OpenaccLocalRefine.F90"
PARENT = XU / "2DRBXu2018Openacc.F90"
sys.dont_write_bytecode = True
sys.path.insert(0, str(XU / "网格图"))
import export_mesh as base  # 复用半格整数坐标、物理壁面和线段工具，不使用控制面积画格线

DRIVER = r"""
program export_local_mesh
    use solver
    use, intrinsic :: iso_fortran_env, only: int32,int8
    implicit none
    integer :: l,i,j,u
    integer(int8),allocatable :: mask(:,:),innerClass(:,:)
    real(dp),allocatable :: widths(:)

    call configure()
    if (nGridLevels/=2) error stop 'This figure exports the two-level configuration.'
    do l=0,lastLevel
        call build_grid(l)
        call build_links(l)
        if (l>0) call build_interface(l-1)
    end do
    call build_owned_areas()

    allocate(mask(0:nx-1,0:ny-1),innerClass(0:nx-1,0:ny-1),widths(0:2*ny-1))
    do j=0,ny-1
        do i=0,nx-1
            mask(i,j)=0_int8
            if (is_fluid(i,j)) mask(i,j)=1_int8
            innerClass(i,j)=0_int8
            if (in_coarse_region(0,i,j,grid(0)%stride,.false.)) innerClass(i,j)=1_int8
            if (in_coarse_region(0,i,j,grid(0)%stride,.true.)) innerClass(i,j)=2_int8
        end do
    end do
    do j=0,2*ny-1
        widths(j)=region_width(0,0.0_dp,real(nx,dp),0.5_dp*j+0.25_dp)
    end do
    open(newunit=u,file='mesh.bin',status='replace',access='stream', &
        form='unformatted',action='write',convert='little_endian')
    write(u) 'XULAT001'
    write(u) int([nx,ny,nGridLevels,finsPerPlate,fineLayerCells,roughWidth,roughHeight, &
        sideGap,finGap,pitch,fluidArea],int32)
    do l=0,lastLevel
        write(u) int([grid(l)%stride,grid(l)%n],int32)
        if (l<lastLevel) then
            write(u) int(grid(l)%box,int32),grid(l)%ownedBox
        else
            write(u) [0_int32,0_int32,0_int32,0_int32],[0.0_dp,0.0_dp,0.0_dp,0.0_dp]
        end if
        write(u) int(grid(l)%ix,int32),int(grid(l)%iy,int32),int(grid(l)%receiver,int32),grid(l)%area
    end do
    write(u) mask,innerClass
    write(u) int(grid(0)%coreY,int32),int(grid(0)%nGrooves,int32)
    write(u) int(grid(0)%grooveX(:,1:grid(0)%nGrooves),int32),widths
    do l=0,lastLevel
        write(u) int(grid(l)%pullFrom(1:4,:),int32)
    end do
    write(u) int(size(coupling(0)%fineTarget),int32)
    write(u) int(coupling(0)%fineTarget,int32),int(coupling(0)%coarseDonor,int32)
    close(u)
end program export_local_mesh
"""


def read_mesh(path: Path):
    raw = path.read_bytes()
    assert raw[:8] == b"XULAT001"
    at = 8

    def take(dtype, count):
        nonlocal at
        values = np.frombuffer(raw, dtype=dtype, count=count, offset=at)
        at += values.nbytes
        return values

    nx, ny, nl, fins, band, width, height, side, gap, pitch, fluid_area = map(int, take("<i4", 11))
    levels = []
    for _ in range(nl):
        stride, n = map(int, take("<i4", 2))
        box = tuple(map(int, take("<i4", 4)))
        owned_box = tuple(map(float, take("<f8", 4)))
        ix, iy, receiver = (take("<i4", n) for _ in range(3))
        area = take("<f8", n)
        levels.append(base.Level(stride, ix, iy, receiver, area, box, owned_box))
    fluid = take("u1", nx*ny).reshape(ny, nx).astype(bool)
    inner = take("u1", nx*ny).reshape(ny, nx)
    core_y = tuple(map(int, take("<i4", 2)))
    n_grooves = int(take("<i4", 1)[0])
    grooves = [tuple(map(int, v)) for v in take("<i4", 2*n_grooves).reshape(-1, 2)]
    widths = take("<f8", 2*ny)
    links = [take("<i4", 4*len(level.ix)).reshape(-1, 4) for level in levels]
    n_targets = int(take("<i4", 1)[0])
    fine_targets = take("<i4", n_targets)
    coarse_donors = take("<i4", 4*n_targets).reshape(-1, 4)
    assert at == len(raw)
    mesh = base.Mesh(nx, ny, levels, fins, band, width, height, side, gap, pitch, fluid_area, fluid)
    return mesh, core_y, grooves, widths, inner, links, fine_targets, coarse_donors


def owned_rectangles(mesh, core_y, grooves):
    """半格整数坐标：严格等同于 Fortran region_area 中的互不重叠矩形。"""
    s = mesh.levels[0].stride
    x0, x1, y0, y1 = (round(v*2) for v in mesh.levels[0].owned_box)
    a, b = 2*core_y[0]+1+s, 2*core_y[1]+1-s
    rects = [(x0, a, x1, b)]
    for gl, gr in grooves:
        p, q = 2*gl+1+s, 2*gr+1-s
        rects += [(p, y0, q, a), (p, b, q, y1)]
    assert all(xa < xb and ya < yb for xa, ya, xb, yb in rects)
    return rects


def cell_bounds(level):
    s = level.stride
    x, y = 2*level.ix+1, 2*level.iy+1
    return x-s, y-s, x+s, y+s


def check_coverage(mesh, rects, widths):
    """逐半格微元检查面积，不依赖仅比较全域总面积。"""
    coarse_mask = np.zeros((2*mesh.ny, 2*mesh.nx), dtype=bool)
    for x0, y0, x1, y1 in rects:
        assert not coarse_mask[y0:y1, x0:x1].any()
        coarse_mask[y0:y1, x0:x1] = True
    fluid = np.repeat(np.repeat(mesh.fluid, 2, axis=0), 2, axis=1)
    assert not (coarse_mask & ~fluid).any()
    fine_mask = fluid & ~coarse_mask
    assert np.array_equal(coarse_mask.sum(axis=1)/2, widths)
    for level, owner in zip(mesh.levels, (coarse_mask, fine_mask), strict=True):
        x0, y0, x1, y1 = cell_bounds(level)
        assert np.all((x0 >= 0) & (y0 >= 0) & (x1 <= 2*mesh.nx) & (y1 <= 2*mesh.ny))
        sums = np.pad(owner.cumsum(0, dtype=np.int32).cumsum(1, dtype=np.int32), ((1, 0), (1, 0)))
        areas = sums[y1, x1] - sums[y0, x1] - sums[y1, x0] + sums[y0, x0]
        assert np.array_equal(areas, 4*level.area)
        assert int(areas.sum()) == int(owner.sum())
        assert np.all(level.area[level.receiver != 0] == 0)
        # 同层固定间距的格子不重叠；每个独占微元必须落在本层一个活跃格子内。
        assert len(np.unique(level.iy*mesh.nx+level.ix)) == len(level.ix)
        assert np.all((level.ix%level.stride == 0) & (level.iy%level.stride == 0))
        assert np.all(mesh.fluid[level.iy, level.ix])
    assert int(fluid.sum()) == 4*mesh.fluid_area
    # 检查粗格心不进入四壁、肋的名义细带。
    x, y = mesh.levels[0].ix, mesh.levels[0].iy
    b = mesh.band
    near = (x < b) | (x >= mesh.nx-b) | (y < b) | (y >= mesh.ny-b)
    for k in range(mesh.fins):
        left = mesh.side_gap+k*mesh.pitch
        near |= ((x >= left-b) & (x < left+mesh.width+b)) & (
            (y < mesh.height+b) | (y >= mesh.ny-mesh.height-b)
        )
    assert not near.any()
    elementary = np.ones_like(mesh.fluid)
    for x0, y0, x1, y1 in base.solid_rectangles(mesh):
        elementary[y0//2:y1//2, x0//2:x1//2] = False
    assert np.array_equal(elementary, mesh.fluid)


def receiver_rectangles(mesh, core_y, grooves, inner):
    """在实际 C2F 接收/粗层供体格点轮廓着色，不使用独占控制面积的格面。"""
    s = mesh.levels[0].stride
    x0, x1, y0, y1 = mesh.levels[0].box
    x0, x1, y0, y1 = x0+s, x1-s, y0+s, y1-s
    a, b = core_y[0]+s, core_y[1]-s
    rects = [(x0, a, x1, b)]
    for gl, gr in grooves:
        rects += [(gl+s, y0, gr-s, a), (gl+s, b, gr-s, y1)]
    expected = np.zeros_like(mesh.fluid)
    for xa, ya, xb, yb in rects:
        assert xa < xb and ya < yb
        expected[ya:yb+1, xa:xb+1] = True
    # 由源码导出的逐格点 in_coarse_region(...,stride,.false.) 核对整个轮廓。
    assert np.array_equal(expected, inner >= 1)
    return [tuple(2*v+1 for v in rect) for rect in rects]


def validate_links(mesh, inner, links, targets, donors, solids):
    """核对实际轴向格点链、半步长壁面和每一个 C2F 共点/悬挂点。"""
    directions = ((1, 0), (0, 1), (-1, 0), (0, -1))
    opposite = (2, 3, 0, 1)
    walls = defaultdict(list)
    for direction, constant, a, b in base.outline(mesh, solids):
        walls[direction, constant].append((a, b))
    wall_count = 0
    for l, (level, pull) in enumerate(zip(mesh.levels, links, strict=True)):
        s = level.stride
        for k, (dx, dy) in enumerate(directions):
            n = np.flatnonzero(pull[:, k] > 0)
            m = pull[n, k]-1
            assert np.all(level.ix[m] == level.ix[n]-s*dx)
            assert np.all(level.iy[m] == level.iy[n]-s*dy)
            assert np.all(pull[m, opposite[k]] == n+1)
            n = np.flatnonzero(pull[:, k] < 0)
            if len(n):
                assert l == 1 and s == 1
            # 虚邻点在外侧一个细格距，壁面恰处在真格点与虚邻点的中间。
            for i in n:
                x, y = 2*int(level.ix[i])+1, 2*int(level.iy[i])+1
                wx, wy = x-dx, y-dy
                key, tangent = (("v", wx), wy) if dx else (("h", wy), wx)
                assert any(a <= tangent <= b for a, b in walls[key])
                wall_count += 1

    coarse, fine = mesh.levels
    fine_lookup = np.zeros_like(mesh.fluid, dtype=np.int32)
    fine_lookup[fine.iy, fine.ix] = np.arange(1, len(fine.ix)+1)
    assert np.array_equal(fine_lookup > 0, mesh.fluid & (inner != 2))
    assert not ((inner >= 1) & ~mesh.fluid).any()
    assert np.array_equal(targets, np.flatnonzero(fine.receiver == -1)+1)
    i = targets-1
    x, y = fine.ix[i], fine.iy[i]
    s = coarse.stride
    dx, dy = x%s, y%s
    assert np.all(inner[y, x] == 1)
    shared = (dx == 0) & (dy == 0)
    co = donors[shared, 0]-1
    assert np.all(co >= 0)
    assert np.all(coarse.ix[co] == x[shared]) and np.all(coarse.iy[co] == y[shared])
    hanging = ~shared
    assert np.all(dx[hanging]+dy[hanging] == s//2)
    a, b = donors[hanging, 1]-1, donors[hanging, 2]-1
    xx, yy, hx, hy = x[hanging], y[hanging], dx[hanging], dy[hanging]
    assert np.all(a >= 0) and np.all(b >= 0)
    assert np.all(coarse.ix[a] == xx-hx) and np.all(coarse.ix[b] == xx+hx)
    assert np.all(coarse.iy[a] == yy-hy) and np.all(coarse.iy[b] == yy+hy)
    # 悬挂格点把源粗格边严格一分为二；两端和中点都是实际存在的格点。
    k_forward = np.where(hx > 0, 2, 3)
    k_backward = np.where(hx > 0, 0, 1)
    assert np.all(links[0][a, k_forward] == b+1)
    fa = fine_lookup[coarse.iy[a], coarse.ix[a]]
    fb = fine_lookup[coarse.iy[b], coarse.ix[b]]
    assert np.all(fa > 0) and np.all(fb > 0)
    assert np.all(links[1][i[hanging], k_backward] == fa)
    assert np.all(links[1][i[hanging], k_forward] == fb)
    assert np.all(inner[coarse.iy[a], coarse.ix[a]] == 1)
    assert np.all(inner[coarse.iy[b], coarse.ix[b]] == 1)
    return wall_count, int(shared.sum()), int(hanging.sum())


def lattice_edges(level, pull, selected=None, inner=None):
    """只连接 pullFrom 中真实存在的水平/竖直格点链，坐标是 (i+0.5,j+0.5)。"""
    if selected is None:
        selected = np.ones(len(level.ix), dtype=bool)
    edges = defaultdict(list)
    count = 0
    for k, direction in ((2, "h"), (3, "v")):  # pullFrom 的 k=3/4 是右/上邻点
        n = np.flatnonzero((pull[:, k] > 0) & selected)
        m = pull[n, k]-1
        n = n[selected[m]]
        m = pull[n, k]-1
        if inner is not None:
            # 以实际共点轮廓为边界，不切断粗格边，也不跨过凹角。
            assert np.all(inner[(level.iy[n]+level.iy[m])//2,
                                (level.ix[n]+level.ix[m])//2] >= 1)
        count += len(n)
        for i, j in zip(n, m, strict=True):
            x0, y0 = 2*int(level.ix[i])+1, 2*int(level.iy[i])+1
            x1, y1 = 2*int(level.ix[j])+1, 2*int(level.iy[j])+1
            if direction == "h":
                edges["h", y0].append((x0, x1))
            else:
                edges["v", x0].append((y0, y1))
    return base.merge_edges(edges), count


def draw_lattice(path, mesh, coarse_edges, fine_edges, rects, solids, bounds, pixels_per_fine,
                 mark_nodes=False, coarse_selected=None):
    """实际格点连线视图：壁面半步长独立画；粗层在 C2F 共点轮廓与细层相接。"""
    x0, y0, x1, y1 = bounds
    margin, scale = (2 if mark_nodes else 6), pixels_per_fine//2
    w, h = (x1-x0+2*margin)*scale+1, (y1-y0+2*margin)*scale+1
    left, top = x0-margin, 2*mesh.ny-y1-margin
    vw, vh = x1-x0+2*margin, y1-y0+2*margin
    fine_fill, coarse_fill, solid_fill = "#eaf5ed", "#eff2f6", "#f3e1dd"
    fine_line, coarse_line = "#5c986d", "#718296"
    wall_line = "#282828"
    coarse_fill_rects = [r for q in rects if (r := base.intersect(q, bounds)) is not None]
    solid_fill_rects = [r for q in solids if (r := base.intersect(q, bounds)) is not None]
    layers = [
        ("L1_fine_lattice", base.crop_segments(fine_edges, bounds), fine_line, 0.20),
        ("L0_coarse_lattice", base.crop_segments(coarse_edges, bounds), coarse_line, 0.24),
        ("physical_walls", base.crop_segments(base.outline(mesh, solids), bounds), wall_line, 0.34),
    ]
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w-1}" height="{h-1}" '
        f'viewBox="{left} {top} {vw} {vh}">',
        f'<title>Xu S={mesh.fins}, N={mesh.ny}, actual lattice-node connections</title>',
        f'<rect x="{left}" y="{top}" width="{vw}" height="{vh}" fill="white"/>',
        f'<g transform="translate(0,{2*mesh.ny}) scale(1,-1)">',
    ]
    image = Image.new("RGB", (w, h), "white")
    pen = ImageDraw.Draw(image)

    def point(x, y):
        return (x-x0+margin)*scale, (y1-y+margin)*scale

    for label, color, rs in (("fine_region", fine_fill, [bounds]),
                             ("coarse_region", coarse_fill, coarse_fill_rects),
                             ("solid", solid_fill, solid_fill_rects)):
        svg.append(f'<g id="{label}" fill="{color}">')
        for a, b, c, d in rs:
            svg.append(f'<rect x="{a}" y="{b}" width="{c-a}" height="{d-b}"/>')
            pen.rectangle([point(a, d), point(c, b)], fill=color)
        svg.append("</g>")
    for name, segments, color, width in layers:
        svg.append(f'<path id="{name}" d="{base.svg_path(segments)}" fill="none" '
                   f'stroke="{color}" stroke-width="{width}" stroke-linecap="butt"/>')
        for a, b, c, d in map(base.endpoints, segments):
            pen.line([point(a, b), point(c, d)], fill=color, width=max(1, round(width*scale)))
    if mark_nodes:
        for l, mask, color in ((1, None, fine_line), (0, coarse_selected, coarse_line)):
            level = mesh.levels[l]
            xx, yy = 2*level.ix+1, 2*level.iy+1
            keep = (xx >= x0) & (xx <= x1) & (yy >= y0) & (yy <= y1)
            if mask is not None:
                keep &= mask
            svg.append(f'<g id="L{l}_actual_nodes" fill="{color}">')
            radius = max(2, round(0.12*scale))
            for x, y in zip(xx[keep], yy[keep], strict=True):
                x, y = int(x), int(y)
                svg.append(f'<circle cx="{x}" cy="{y}" r="0.12"/>')
                a, b = point(x, y)
                pen.ellipse((a-radius, b-radius, a+radius, b+radius), fill=color)
            svg.append("</g>")
    svg += ["</g>", "</svg>", ""]
    path.with_suffix(".svg").write_text("\n".join(svg), encoding="utf-8")
    image.save(path.with_suffix(".png"), dpi=(600, 600), optimize=True)


def detail_bounds(mesh, core_y):
    center2 = 2*mesh.side_gap+mesh.width
    span = max(mesh.height+mesh.band+24, mesh.width+2*mesh.band+24)
    return max(0, center2-span), 0, min(2*mesh.nx, center2+span), min(2*mesh.ny, 2*(core_y[0]+24))


def close_bounds(mesh, x, y, span=14):
    return max(0, x-span), max(0, y-span), min(2*mesh.nx, x+span), min(2*mesh.ny, y+span)


def main():
    compiler = shutil.which("gfortran")
    assert compiler
    parent_sha = base.sha256(PARENT)
    new_sha = base.sha256(SOURCE)
    text = SOURCE.read_text(encoding="utf-8-sig")
    modules = re.split(r"(?im)^program\s+main\s*$", text, maxsplit=1)
    assert len(modules) == 2
    with tempfile.TemporaryDirectory(prefix="xu_local_mesh_") as tmp:
        work = Path(tmp)
        assert str(work).isascii()
        (work/"export.F90").write_text(modules[0]+DRIVER, encoding="utf-8")
        flags = [compiler, "-cpp", "-ffree-line-length-none"]
        subprocess.run(flags+["-fsyntax-only", "export.F90"], cwd=work, check=True)
        exe = work/"export.exe"
        subprocess.run(flags+["-O2", "-fcheck=bounds", "export.F90", "-o", str(exe)], cwd=work, check=True)
        for name, archive in base.CASES:
            case = XU/"p100"/archive
            manifest = {line.split(maxsplit=1)[1].strip(): line.split()[0]
                        for line in (case/"source/input.sha256").read_text().splitlines()}
            assert manifest[PARENT.name] == parent_sha
            assert manifest["case.nml"] == base.sha256(case/"source/case.nml")
            stage = work/name
            stage.mkdir()
            shutil.copy2(case/"source/case.nml", stage/"case.nml")
            subprocess.run([str(exe), "case.nml"], cwd=stage, check=True)
            mesh, core_y, grooves, widths, inner, links, targets, donors = read_mesh(stage/"mesh.bin")
            rects = owned_rectangles(mesh, core_y, grooves)
            check_coverage(mesh, rects, widths)
            solids = base.solid_rectangles(mesh)
            wall_count, shared, hanging = validate_links(mesh, inner, links, targets, donors, solids)
            node_rects = receiver_rectangles(mesh, core_y, grooves, inner)
            coarse, fine = mesh.levels
            coarse_selected = inner[coarse.iy, coarse.ix] >= 1
            coarse_edges, composite_count = lattice_edges(coarse, links[0], coarse_selected, inner)
            fine_edges, fine_count = lattice_edges(fine, links[1])
            full_coarse_edges, full_coarse_count = lattice_edges(coarse, links[0])
            out = HERE/"网格图"/name
            out.mkdir(parents=True, exist_ok=True)
            full = (0, 0, 2*mesh.nx, 2*mesh.ny)
            draw_lattice(out/"全域网格", mesh, coarse_edges, fine_edges, node_rects, solids, full, 8)
            draw_lattice(out/"局部放大", mesh, coarse_edges, fine_edges, node_rects, solids, detail_bounds(mesh, core_y), 20)
            # 完整重叠视图保留粗层全部实际轴向链，而不是合并视图中的内轮廓。
            base.draw(out/"全层重叠网格", mesh, [full_coarse_edges, fine_edges], solids, full, 8)
            s = coarse.stride
            cx, cy = grooves[0][1]-s, core_y[0]+s
            assert inner[cy, cx] == 1
            assert ((coarse.ix == cx) & (coarse.iy == cy)).any()
            assert ((fine.ix == cx) & (fine.iy == cy)).any()
            for stem, bounds in (
                ("外壁半步长", (0, 0, 16, 16)),
                ("粗糙壁半步长", close_bounds(mesh, 2*mesh.side_gap, 2*mesh.height)),
                ("粗细交界细节", close_bounds(mesh, 2*cx+1, 2*cy+1)),
            ):
                draw_lattice(out/stem, mesh, coarse_edges, fine_edges, node_rects, solids, bounds, 60,
                             mark_nodes=True, coarse_selected=coarse_selected)
            print(f"{name}: nodes={[len(v.ix) for v in mesh.levels]}, "
                  f"wall half-links={wall_count}, C2F coincident/hanging={shared}/{hanging}, "
                  f"axial links coarse/fine={full_coarse_count}/{fine_count}, "
                  f"composite coarse links={composite_count}; per-node area and interface checks passed",
                  flush=True)
    assert base.sha256(PARENT) == parent_sha and base.sha256(SOURCE) == new_sha
    print(f"source SHA-256: {new_sha}")


if __name__ == "__main__":
    main()
