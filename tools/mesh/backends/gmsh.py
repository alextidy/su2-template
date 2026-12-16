"""
Mesher backend "gmsh": unstructured tetrahedral meshes with Gmsh (https://gmsh.info, GPL),
through its Python API.

    pip install gmsh            (into the Python that runs generate_mesh.py, e.g. the SU2 venv)
    ~/dev/SU2/.venv/bin/python tools/mesh/generate_mesh.py --backend gmsh [--dry-run]

Geometry
    CAD (.step .stp .iges .igs .brep .brp)  read with OpenCASCADE: boolean operations, so the
        box may cut the body (half models on a symmetry plane), several bodies are fine.
    Surface meshes (.stl .obj .ply)          read as discrete surfaces (feature edges found by
        angle, option stl_angle): the body must be closed; external flow needs it wholly
        inside the box (no cut planes); periodic surface patches usually need CAD (the two
        sides are rebuilt in pieces that need not match).
    Units are the geometry's (a mm CAD stays in mm: set prep_scale 0.001).

How the neutral MESH description maps onto Gmsh
    region external        fluid = box minus the body
    region internal        fluid = the body itself (the box is its bounding box, for "faces")
    region both            not supported
    domain                 body_lengths / relative / bounds, as described in generate_mesh.py
                           (None: 5 body lengths on every side)
    cut_planes             accepted when the plane is a box face (the box then cuts the body)
    periodic ["y"]         the box faces ymin / ymax are meshed periodic (translation)
    base_cells             element size h0 = box length along x / base_cells (default 30)
    wall_level             wall element size h0 / 2**wall_level (default 4), growing to h0 over
                           layers_per_level x (2**wall_level - 1) wall sizes (default 3 layers)
    edge_refinement        sharp_edges: edges / 2**levels more at the body's edges (CAD: every
                           edge of the walls; STL: the feature edges); thin_walls: ignored
    refinement_regions     box, sphere, cylinder: exact (element size h0 / 2**level inside);
                           file: the STL's bounding box (an approximation; recorded)
    boundary_layer         ignored (Gmsh has no 3D prism layers through this API); recorded
    geometry_unit          ignored
    patches faces          boundary surfaces lying on that face of the box
    patches surface        boundary surfaces lying on the STL (within surface_tol)
    MARKER_PERIODIC pair   of surface patches with SETTINGS periodic_transform (a rotation
                           about a coordinate axis, or a translation): meshed periodic
Every boundary surface no patch claims is the wall. The CGNS has one section per Gmsh
surface (ZoneBC S_<tag>); su2_mesh_prep groups them into one marker per patch.

backend_options
    algorithm_3d       1 Delaunay (default), 10 HXT (parallel, faster; more slivers), 4 Frontal
    algorithm_2d       6 Frontal-Delaunay (default), 5 Delaunay, 1 MeshAdapt
    optimize           "netgen" (default): Gmsh's and Netgen's tetrahedron optimisation (removes
                       most slivers; slower); true: Gmsh's only; false: none
    threads            0 = all cores (default)
    curvature_points   elements per 2 pi of curvature (0 = off, default)
    transition_layers  overrides layers_per_level for the wall transition
    stl_angle          feature angle in degrees for surface meshes (default 40)
    surface_tol        distance (geometry units) within which a surface lies on a patch STL
                       (default 1e-3 x the body size)
    gmsh_options       {"Mesh.Smoothing": 5, ...}: any Gmsh option, set last
"""
from __future__ import annotations

import math
import struct
from pathlib import Path

import numpy as np

NAME = "gmsh"
CAD_EXT = {".step", ".stp", ".iges", ".igs", ".brep", ".brp"}
SURF_EXT = {".stl", ".obj", ".ply"}
FACES = {"xmin": (0, 0), "xmax": (0, 1), "ymin": (1, 0), "ymax": (1, 1), "zmin": (2, 0), "zmax": (2, 1)}
OUT_EXT = {"cgns": ".cgns", "vtk": ".vtk", "inp": ".inp"}
DEFAULTS = {"base_cells": 30, "wall_level": 4, "layers": 3}


def version() -> str:
    import gmsh
    return f"Gmsh {gmsh.__version__}"


def list_options() -> str:
    return __doc__[__doc__.index("backend_options"):]


# ------------------------------------------------------------------ helpers --
def read_stl(path) -> np.ndarray:
    """Triangles (n, 3, 3) of an ASCII or binary STL."""
    raw = Path(path).read_bytes()
    if raw[:5].lower() == b"solid" and b"facet" in raw[:2000]:
        v = [float(x) for line in raw.decode(errors="ignore").splitlines()
             if line.strip().startswith("vertex") for x in line.split()[1:4]]
        return np.array(v).reshape(-1, 3, 3)
    n = struct.unpack("<I", raw[80:84])[0]
    rec = np.frombuffer(raw, dtype=np.dtype([("n", "<f4", 3), ("v", "<f4", 9), ("a", "<u2")]), count=n, offset=84)
    return rec["v"].astype(float).reshape(-1, 3, 3)


def point_tri_distance(p: np.ndarray, tri: np.ndarray) -> np.ndarray:
    """Distance of each point (m, 3) to the nearest triangle of tri (n, 3, 3)."""
    best = np.full(len(p), np.inf)
    for i in range(0, len(tri), 20000):
        t = tri[i:i + 20000]
        a, b, c = t[:, 0], t[:, 1], t[:, 2]
        nrm = np.cross(b - a, c - a)
        ln = np.linalg.norm(nrm, axis=1)
        ok = ln > 0
        a, b, c, nrm, ln = a[ok], b[ok], c[ok], nrm[ok], ln[ok]
        nrm = nrm / ln[:, None]
        for j, q in enumerate(p):
            d_plane = np.einsum("ij,ij->i", q - a, nrm)
            proj = q - d_plane[:, None] * nrm
            inside = np.ones(len(a), bool)
            for u, v in ((a, b), (b, c), (c, a)):
                inside &= np.einsum("ij,ij->i", np.cross(v - u, proj - u), nrm) >= 0
            d = np.where(inside, np.abs(d_plane), np.inf)
            for u, v in ((a, b), (b, c), (c, a)):
                e = v - u
                s = np.clip(np.einsum("ij,ij->i", q - u, e) / np.maximum(np.einsum("ij,ij->i", e, e), 1e-300), 0, 1)
                d = np.minimum(d, np.linalg.norm(q - (u + s[:, None] * e), axis=1))
            best[j] = min(best[j], d.min()) if len(d) else best[j]
    return best


def box_from_domain(dom, lo, hi):
    """[[xmin, xmax], [ymin, ymax], [zmin, zmax]] from the neutral domain description."""
    size = hi - lo
    big = float(size.max())
    dom = dom or {"body_lengths": {a: [5, 5] for a in "xyz"}}
    box = [[float(lo[i]), float(hi[i])] for i in range(3)]
    if "bounds" in dom:
        for i, a in enumerate("xyz"):
            if a in dom["bounds"]:
                box[i] = [float(v) for v in dom["bounds"][a]]
        return box
    kind = "body_lengths" if "body_lengths" in dom else "relative" if "relative" in dom else None
    if kind is None:
        raise SystemExit(f"gmsh: unknown domain {dom}")
    for i, a in enumerate("xyz"):
        ks = dom[kind].get(a, [5, 5])
        ref = big if kind == "body_lengths" else float(size[i])
        for side, k in enumerate(ks):
            if isinstance(k, dict):
                box[i][side] = float(k["abs"])
            else:
                box[i][side] = float(lo[i] - k * ref) if side == 0 else float(hi[i] + k * ref)
    return box


def rotation_affine(axis: int, ang_deg: float, centre) -> list[float]:
    c, s = math.cos(math.radians(ang_deg)), math.sin(math.radians(ang_deg))
    r = np.eye(3)
    i, j = [(1, 2), (2, 0), (0, 1)][axis]
    r[i, i], r[i, j], r[j, i], r[j, j] = c, -s, s, c
    t = np.asarray(centre, float) - r @ np.asarray(centre, float)
    m = np.eye(4)
    m[:3, :3], m[:3, 3] = r, t
    return [float(v) for v in m.ravel()]


def translation_affine(d) -> list[float]:
    m = np.eye(4)
    m[:3, 3] = d
    return [float(v) for v in m.ravel()]


def tet_scaled_jacobian(x: np.ndarray) -> np.ndarray:
    """Scaled Jacobian of tetrahedra x (n, 4, 3): the smallest, over the four corners, of
    det(e1, e2, e3) / (|e1| |e2| |e3|), times sqrt(2) so that a regular tetrahedron gives 1."""
    out = np.full(len(x), np.inf)
    for c, (i, j, k) in enumerate(((1, 2, 3), (2, 0, 3), (0, 1, 3), (1, 0, 2))):
        e1, e2, e3 = x[:, i] - x[:, c], x[:, j] - x[:, c], x[:, k] - x[:, c]
        det = np.einsum("ij,ij->i", np.cross(e1, e2), e3)
        ln = np.linalg.norm(e1, axis=1) * np.linalg.norm(e2, axis=1) * np.linalg.norm(e3, axis=1)
        out = np.minimum(out, det / np.maximum(ln, 1e-300))
    return out * math.sqrt(2.0)


# -------------------------------------------------------------------- build --
def build(job) -> dict:
    import gmsh

    mesh, opt, log = job["mesh"], job["options"], job["log"]
    settings = job.get("settings") or {}
    fmt = job["output_format"]
    if fmt not in OUT_EXT:
        raise SystemExit(f"gmsh: output_format {fmt} not supported (have {list(OUT_EXT)})")
    region = mesh.get("region") or "external"
    if region not in ("external", "internal"):
        raise SystemExit(f"gmsh: region {region} not supported (external, internal)")
    geom = Path(job["geometry"])
    ext = geom.suffix.lower()
    if ext not in CAD_EXT | SURF_EXT:
        raise SystemExit(f"gmsh: geometry type {ext} not supported ({sorted(CAD_EXT | SURF_EXT)})")
    ignored, approx = [], []

    gmsh.initialize(["-noenv"], readConfigFiles=False)
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.logger.start()
    try:
        gmsh.model.add(job["name"])
        # ---- geometry and fluid volume
        if ext in CAD_EXT:
            occ = gmsh.model.occ
            gmsh.option.setNumber("Geometry.OCCImportLabels", 0)   # STEP labels break CGNS names (32 chars)
            occ.importShapes(str(geom))
            occ.healShapes()
            occ.synchronize()
            bodies = gmsh.model.getEntities(3)
            if not bodies:
                surfs = [t for _, t in gmsh.model.getEntities(2)]
                sl = occ.addSurfaceLoop(surfs, sewing=True)
                bodies = [(3, occ.addVolume([sl]))]
                occ.synchronize()
            xmn, ymn, zmn, xmx, ymx, zmx = gmsh.model.getBoundingBox(-1, -1)
            lo, hi = np.array([xmn, ymn, zmn]), np.array([xmx, ymx, zmx])
            box = box_from_domain(mesh.get("domain"), lo, hi) if region == "external" else \
                [[float(lo[i]), float(hi[i])] for i in range(3)]
            if region == "external":
                b = occ.addBox(box[0][0], box[1][0], box[2][0], box[0][1] - box[0][0],
                               box[1][1] - box[1][0], box[2][1] - box[2][0])
                fluid, _ = occ.cut([(3, b)], bodies)
            else:
                fluid = bodies if len(bodies) == 1 else occ.fuse(bodies[:1], bodies[1:])[0]
            occ.synchronize()
            curves_all = True
        else:
            gmsh.merge(str(geom))
            ang = math.radians(float(opt.get("stl_angle", 40)))
            gmsh.model.mesh.classifySurfaces(ang, True, True, math.pi)
            gmsh.model.mesh.createGeometry()
            geo = gmsh.model.geo
            body_surfs = [t for _, t in gmsh.model.getEntities(2)]
            xmn, ymn, zmn, xmx, ymx, zmx = gmsh.model.getBoundingBox(-1, -1)
            lo, hi = np.array([xmn, ymn, zmn]), np.array([xmx, ymx, zmx])
            sl_body = geo.addSurfaceLoop(body_surfs)
            if region == "external":
                box = box_from_domain(mesh.get("domain"), lo, hi)
                if any(box[i][0] >= lo[i] or box[i][1] <= hi[i] for i in range(3)):
                    raise SystemExit("gmsh: a surface-mesh body must lie wholly inside the box "
                                     "(use a CAD file for half models / cut planes)")
                p = {}
                for ix in (0, 1):
                    for iy in (0, 1):
                        for iz in (0, 1):
                            p[ix, iy, iz] = geo.addPoint(box[0][ix], box[1][iy], box[2][iz])
                def line(a, b):
                    return geo.addLine(p[a], p[b])
                L = {}
                for a in p:
                    for k in range(3):
                        if a[k] == 0:
                            b = list(a); b[k] = 1; b = tuple(b)
                            L[a, b] = line(a, b)
                def ln(a, b):
                    return L[a, b] if (a, b) in L else -L[b, a]
                quads = []
                for k in range(3):
                    for side in (0, 1):
                        i, j = [m for m in range(3) if m != k]
                        def pt(u, v):
                            q = [0, 0, 0]; q[k], q[i], q[j] = side, u, v; return tuple(q)
                        c = [pt(0, 0), pt(1, 0), pt(1, 1), pt(0, 1)]
                        cl = geo.addCurveLoop([ln(c[0], c[1]), ln(c[1], c[2]), ln(c[2], c[3]), ln(c[3], c[0])])
                        quads.append(geo.addPlaneSurface([cl]))
                sl_box = geo.addSurfaceLoop(quads)
                vol = geo.addVolume([sl_box, sl_body])
            else:
                box = [[float(lo[i]), float(hi[i])] for i in range(3)]
                vol = geo.addVolume([sl_body])
            geo.synchronize()
            fluid = [(3, vol)]
            curves_all = False
            if mesh.get("cut_planes"):
                raise SystemExit("gmsh: cut_planes need a CAD geometry (surface meshes cannot be cut)")
        big = float((hi - lo).max())

        for cp in mesh.get("cut_planes") or []:
            a, v = cp.replace(" ", "").split("=")
            i = "xyz".index(a)
            if not any(abs(box[i][s] - float(v)) <= 1e-9 * big + 1e-12 for s in (0, 1)):
                raise SystemExit(f"gmsh: cut plane {cp} must be a face of the box (set it in the domain, "
                                 f"e.g. {{\"abs\": {v}}})")

        # ---- boundary surfaces and patches
        bnd = sorted({t for _, t in gmsh.model.getBoundary(fluid, combined=True, oriented=False)})
        bb = {t: gmsh.model.getBoundingBox(2, t) for t in bnd}
        tol_face = 1e-6 * max(big, max(box[i][1] - box[i][0] for i in range(3)))

        def on_face(t, face):
            i, side = FACES[face]
            b = bb[t]
            return abs(b[i] - box[i][side]) <= tol_face and abs(b[i + 3] - box[i][side]) <= tol_face

        def samples(t):
            pts = []
            if gmsh.model.getType(2, t) == "Discrete surface":
                _, xyz, _ = gmsh.model.mesh.getNodes(2, t, includeBoundary=True)
                pts = np.asarray(xyz).reshape(-1, 3)
                if len(pts) > 60:
                    pts = pts[np.linspace(0, len(pts) - 1, 60).astype(int)]
            else:
                try:
                    umin, umax = gmsh.model.getParametrizationBounds(2, t)
                    uv = [(umin[0] + (umax[0] - umin[0]) * a, umin[1] + (umax[1] - umin[1]) * b)
                          for a in (0.2, 0.4, 0.5, 0.6, 0.8) for b in (0.2, 0.4, 0.5, 0.6, 0.8)]
                    keep = [q for q in uv if gmsh.model.isInside(2, t, list(q), parametric=True)]
                    if keep:
                        pts = np.asarray(gmsh.model.getValue(2, t, [c for q in keep for c in q])).reshape(-1, 3)
                except Exception:       # noqa: BLE001 -- some surface types have no parametrisation
                    pts = []
                if len(pts) == 0:
                    b = bb[t]
                    pts = np.array([[(b[0] + b[3]) / 2, (b[1] + b[4]) / 2, (b[2] + b[5]) / 2]])
            return np.asarray(pts, float)

        stol = float(opt.get("surface_tol") or 1e-3 * big)
        claimed, patch_tags = {}, {}
        for p in mesh.get("patches") or []:
            tags = []
            if p.get("faces"):
                tags = [t for t in bnd for f in p["faces"] if on_face(t, f)]
            else:
                tri = read_stl(p["surface"])
                tlo, thi = tri.reshape(-1, 3).min(0) - stol, tri.reshape(-1, 3).max(0) + stol
                for t in bnd:
                    b = np.array(bb[t])
                    if (b[:3] < tlo - stol).any() or (b[3:] > thi + stol).any():
                        continue
                    if (point_tri_distance(samples(t), tri) <= stol).mean() >= 0.8:
                        tags.append(t)
            dup = [t for t in tags if t in claimed]
            if dup:
                raise SystemExit(f"gmsh: surfaces {dup} of patch {p['name']} already belong to {claimed[dup[0]]}")
            if not tags:
                raise SystemExit(f"gmsh: patch {p['name']} selects no boundary surface")
            for t in tags:
                claimed[t] = p["name"]
            patch_tags[p["name"]] = sorted(set(tags))
        wall = [t for t in bnd if t not in claimed]

        # ---- periodicity
        periodic_info = []
        for a in mesh.get("periodic") or []:
            i = "xyz".index(a)
            smin = [t for t in bnd if on_face(t, a + "min")]
            smax = [t for t in bnd if on_face(t, a + "max")]
            d = np.zeros(3); d[i] = box[i][1] - box[i][0]
            pairs = []
            for t in smax:
                cmax = np.array(bb[t])
                match = [s for s in smin if np.allclose(np.array(bb[s]) + np.r_[d, d], cmax, atol=10 * tol_face)]
                if len(match) != 1:
                    raise SystemExit(f"gmsh: periodic {a}: surface {t} on {a}max has no single partner on {a}min")
                pairs.append((t, match[0]))
            for t, s in pairs:
                gmsh.model.mesh.setPeriodic(2, [t], [s], translation_affine(d))
            periodic_info.append({"axis": a, "pairs": len(pairs)})
        per_patches = [p["name"] for p in mesh.get("patches") or [] if p.get("su2") == "MARKER_PERIODIC" and p.get("surface")]
        ptf = settings.get("periodic_transform")
        if len(per_patches) == 2 and ptf:
            scale = float(settings.get("prep_scale") or 1.0)
            centre = np.array(ptf[:3], float) / scale
            rot, tr = np.array(ptf[3:6], float), np.array(ptf[6:9], float) / scale
            low, high = patch_tags[per_patches[0]], patch_tags[per_patches[1]]
            if len(low) != len(high):
                raise SystemExit(f"gmsh: periodic patches {per_patches} have {len(low)} / {len(high)} surfaces"
                                 + ("; a surface-mesh geometry is split into pieces that need not match on the "
                                    "two sides: use a CAD geometry (STEP, IGES, BREP) for periodic meshes"
                                    if ext in SURF_EXT else ""))
            if np.count_nonzero(rot) == 1:
                axis = int(np.nonzero(rot)[0][0])
                cands = [rotation_affine(axis, float(rot[axis]), centre), rotation_affine(axis, -float(rot[axis]), centre)]
            elif np.count_nonzero(rot) == 0:
                cands = [translation_affine(tr), translation_affine(-tr)]
            else:
                raise SystemExit("gmsh: periodic_transform must rotate about one coordinate axis, or translate")
            done = False
            for A in cands:
                M = np.array(A).reshape(4, 4)
                pairs = []
                for s in low:
                    c = np.array(samples(s)).mean(0)
                    cm = M[:3, :3] @ c + M[:3, 3]
                    dist = {t: np.linalg.norm(np.array(samples(t)).mean(0) - cm) for t in high}
                    t = min(dist, key=dist.get)
                    if dist[t] <= 50 * stol:
                        pairs.append((t, s))
                if len(pairs) == len(low):
                    for t, s in pairs:
                        gmsh.model.mesh.setPeriodic(2, [t], [s], A)
                    periodic_info.append({"patches": per_patches, "pairs": len(pairs), "affine": A})
                    done = True
                    break
            if not done:
                raise SystemExit(f"gmsh: no surface of {per_patches[1]} matches {per_patches[0]} under periodic_transform")
        elif len(per_patches) == 2:
            ignored.append("periodic surface patches without SETTINGS periodic_transform: not meshed periodic")

        # ---- sizes
        nb = mesh.get("base_cells") or DEFAULTS["base_cells"]
        lev = mesh.get("wall_level") if mesh.get("wall_level") is not None else DEFAULTS["wall_level"]
        lpl = mesh.get("layers_per_level")
        layers = float(opt.get("transition_layers") or (np.mean(lpl) if lpl else DEFAULTS["layers"]))
        h0 = (box[0][1] - box[0][0]) / nb
        hw = h0 / 2 ** lev
        fld = gmsh.model.mesh.field
        fields = []

        def threshold(dist_field, hmin, n_levels):
            th = fld.add("Threshold")
            fld.setNumber(th, "InField", dist_field)
            fld.setNumber(th, "SizeMin", hmin)
            fld.setNumber(th, "SizeMax", h0)
            fld.setNumber(th, "DistMin", layers * hmin)
            fld.setNumber(th, "DistMax", layers * hmin * (2 ** n_levels - 1) + layers * hmin)
            fld.setNumber(th, "StopAtDistMax", 1)
            return th

        if wall and lev > 0:
            dw = fld.add("Distance")
            fld.setNumbers(dw, "SurfacesList", wall)
            fld.setNumber(dw, "Sampling", 30)
            fields.append(threshold(dw, hw, lev))
        er = mesh.get("edge_refinement") or {}
        if er.get("thin_walls"):
            ignored.append("edge_refinement.thin_walls")
        if er.get("sharp_edges") and wall:
            e = int(er.get("levels") or 1)
            curves = sorted({abs(t) for _, t in gmsh.model.getBoundary([(2, t) for t in wall], combined=False, oriented=False)})
            if curves:
                de = fld.add("Distance")
                fld.setNumbers(de, "CurvesList", curves)
                fld.setNumber(de, "Sampling", 50)
                fields.append(threshold(de, hw / 2 ** e, lev + e))
        for r in mesh.get("refinement_regions") or []:
            h = h0 / 2 ** int(r.get("level", 1))
            if "box" in r or "file" in r:
                if "file" in r:
                    pts = read_stl(r["file"]).reshape(-1, 3)
                    pad = layers * h if r.get("kind", "volume") == "surface" else 0.0
                    bmin, bmax = pts.min(0) - pad, pts.max(0) + pad
                    approx.append(f"refinement region {Path(r['file']).name}: its bounding box")
                else:
                    bmin, bmax = np.array(r["box"]["min"], float), np.array(r["box"]["max"], float)
                f = fld.add("Box")
                for k, a in enumerate("XYZ"):
                    fld.setNumber(f, f"{a}Min", float(bmin[k]))
                    fld.setNumber(f, f"{a}Max", float(bmax[k]))
            elif "sphere" in r:
                f = fld.add("Ball")
                fld.setNumber(f, "Radius", float(r["sphere"]["radius"]))
                for k, a in enumerate("XYZ"):
                    fld.setNumber(f, f"{a}Center", float(r["sphere"]["center"][k]))
            elif "cylinder" in r:
                p0, p1 = np.array(r["cylinder"]["p0"], float), np.array(r["cylinder"]["p1"], float)
                f = fld.add("Cylinder")
                fld.setNumber(f, "Radius", float(r["cylinder"]["radius"]))
                for k, a in enumerate("XYZ"):
                    fld.setNumber(f, f"{a}Center", float((p0[k] + p1[k]) / 2))
                    fld.setNumber(f, f"{a}Axis", float((p1[k] - p0[k]) / 2))
            else:
                raise SystemExit(f"gmsh: unknown refinement region {r}")
            fld.setNumber(f, "VIn", h)
            fld.setNumber(f, "VOut", h0)
            fields.append(f)
        if mesh.get("boundary_layer"):
            ignored.append("boundary_layer (no 3D prism layers)")
        if mesh.get("geometry_unit"):
            ignored.append("geometry_unit")
        if fields:
            fmin = fld.add("Min")
            fld.setNumbers(fmin, "FieldsList", fields)
            fld.setAsBackgroundMesh(fmin)
        hmin = min([hw] + [h0 / 2 ** int(r.get("level", 1)) for r in mesh.get("refinement_regions") or []]
                   + ([hw / 2 ** int(er.get("levels") or 1)] if er.get("sharp_edges") else []))
        g = gmsh.option.setNumber
        g("Mesh.MeshSizeMax", h0)
        g("Mesh.MeshSizeMin", hmin)
        g("Mesh.MeshSizeExtendFromBoundary", 0)
        g("Mesh.MeshSizeFromPoints", 0)
        g("Mesh.MeshSizeFromCurvature", float(opt.get("curvature_points", 0)))
        g("Mesh.Algorithm", int(opt.get("algorithm_2d", 6)))
        g("Mesh.Algorithm3D", int(opt.get("algorithm_3d", 1)))
        g("General.NumThreads", int(opt.get("threads", 0)))
        optimize = opt.get("optimize", "netgen")
        g("Mesh.Optimize", 1 if optimize else 0)
        g("Mesh.OptimizeNetgen", 1 if optimize == "netgen" else 0)
        for k, v in (opt.get("gmsh_options") or {}).items():
            (gmsh.option.setString if isinstance(v, str) else gmsh.option.setNumber)(k, v)

        plan = {"geometry_kernel": "OpenCASCADE" if ext in CAD_EXT else "discrete (surface mesh)",
                "region": region, "box": box, "h0": h0, "h_wall": hw, "h_min": hmin,
                "transition_layers": layers, "fluid_volumes": [t for _, t in fluid],
                "patch_surfaces": patch_tags, "wall_surfaces": wall, "periodic": periodic_info,
                "fields": len(fields), "ignored": ignored, "approximations": approx}
        for k, v in plan.items():
            if k not in ("wall_surfaces",):
                log(f"gmsh plan {k}: {v}")
        if job["dry_run"]:
            return {"plan": plan}

        # ---- mesh and write
        for name, tags in patch_tags.items():
            gmsh.model.addPhysicalGroup(2, tags, name=name)
        if wall:
            gmsh.model.addPhysicalGroup(2, wall, name="wall")
        gmsh.model.addPhysicalGroup(3, [t for _, t in fluid], name="fluid")
        try:
            gmsh.model.mesh.generate(3)
        except Exception as e:      # noqa: BLE001 -- gmsh raises plain Exceptions
            return {"ok": False, "error": f"gmsh meshing failed: {e}", "details": plan}
        product = job["work_dir"] / f"{job['name']}{OUT_EXT[fmt]}"
        gmsh.write(str(product))

        etypes, etags, enodes = gmsh.model.mesh.getElements(3)
        ntag, xyz, _ = gmsh.model.mesh.getNodes()
        coords = np.zeros((int(np.max(ntag)) + 1, 3))
        coords[np.asarray(ntag, np.int64)] = np.asarray(xyz).reshape(-1, 3)
        tets = [np.asarray(n, np.int64).reshape(-1, 4) for et, n in zip(etypes, enodes) if et == 4]
        tets = np.vstack(tets) if tets else np.empty((0, 4), np.int64)
        sj = tet_scaled_jacobian(coords[tets]) if len(tets) else np.empty(0)
        ncells = int(sum(len(np.asarray(t)) for t in etags))
        gamma = np.asarray(gmsh.model.mesh.getElementQualities(
            np.concatenate([np.asarray(t) for t in etags]).astype(np.uint64).tolist(), "gamma")) if ncells else np.empty(0)
        nodes = ntag

        def faces(tags):
            return int(sum(len(np.asarray(et).ravel()) for t in tags
                           for et in gmsh.model.mesh.getElements(2, t)[1]))

        counts = {n: faces(t) for n, t in patch_tags.items()} | {"__wall__": faces(wall)}
        return {
            "ok": True, "product": str(product),
            "patch_sources": {n: [f"S_{t}" for t in tags] for n, tags in patch_tags.items()},
            "wall_sources": [f"S_{t}" for t in wall],
            "raw_sections": {**{n: [f"3_S_{t}" for t in tags] for n, tags in patch_tags.items()},
                             "__wall__": [f"3_S_{t}" for t in wall]},
            "stats": {"cells": ncells, "points": int(len(nodes))},
            "quality": {"sj_min": round(float(sj.min()), 6) if len(sj) else None,
                        "sj_neg_cells": int((sj < 0).sum()), "sj_below_0.1": int((sj < 0.1).sum()), "gamma_min": round(float(gamma.min()), 6) if len(gamma) else None},
            "patch_face_counts": counts,
            "checks": {"ignored": ", ".join(ignored) or "none", "approximations": "; ".join(approx) or "none"},
            "details": plan,
        }
    finally:
        try:
            (job["work_dir"] / "gmsh.log").write_text("\n".join(gmsh.logger.get()))
        except OSError:
            pass
        gmsh.finalize()
