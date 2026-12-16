#!/usr/bin/env python3
"""
Prepare a CGNS mesh (any single-zone unstructured CGNS/HDF5) for SU2: one named
marker per boundary patch, coordinates scaled to SI, boundary checked.

    python3 tools/mesh/su2_mesh_prep.py IN.cgns OUT.cgns [--map MAP.json | --name OLD=NEW ...]
        [--scale S] [--axis-origin X Y Z --axis-dir X Y Z]
    python3 tools/mesh/su2_mesh_prep.py IN.cgns --list       # patches, face counts, extent
    python3 tools/mesh/su2_mesh_prep.py IN.cgns --check      # every boundary face in one patch?

Why
  * SU2's CGNS reader makes one marker per Elements_t section and ignores ZoneBC. Many meshers
    write each patch as several sections (one per element type, e.g. <patch>_TRI_3 /
    <patch>_QUAD_4), so a patch becomes several markers with machine names. MARKER_PERIODIC, inlet profile files and readable
    configs need one marker per patch with a meaningful name. Here the sections are grouped
    through ZoneBC and rewritten as one MIXED section per marker, named after it.
  * Geometry in mm (CAD, voxel models) -> SU2 wants SI: --scale 0.001.
  * Patches holding several walls can be split by a rule (below).

The map (JSON): {"patches": {<patch>: <marker name> | {<rule>: {...}}}}, where <patch> is a
ZoneBC name or a section name (see --list). Patches
not in the map keep their name; several patches mapped to one name are merged.

Split rules
  "split_radial": {"hub": "Hub", "casing": "Casing", "other": "Blade", "tol": 0.5, "dz": 1.0,
                   "band": 3.0}
      Rotational geometries (turbomachinery passages, annular ducts): faces whose centroid
      radius is within tol of the patch's largest (smallest) radius at their axial position
      go to casing (hub), the rest to other (blades, struts). Lengths in mesh units (before
      --scale). The axis is --axis-origin / --axis-dir (default the z axis). "split_walls" is
      accepted as an alias.

The volume sections are kept as they are; ZoneBC is removed (SU2 does not use it, and it
refers to the old sections). Only h5py and numpy are needed (SU2 venv).
"""

from __future__ import annotations

import argparse
import json
import shutil
import sys
from dataclasses import dataclass
from pathlib import Path

import h5py
import numpy as np

# CGNS ElementType_t -> (SU2/VTK type id, nodes per element, dimension)
CGNS_TYPES = {
    5:  (5,  3, 2),    # TRI_3
    7:  (9,  4, 2),    # QUAD_4
    10: (10, 4, 3),    # TETRA_4
    12: (14, 5, 3),    # PYRA_5
    14: (13, 6, 3),    # PENTA_6
    17: (12, 8, 3),    # HEXA_8
}
CGNS_MIXED = 20


@dataclass
class Section:
    name: str
    first: int                      # first global element id (1-based)
    last: int
    vtk: np.ndarray                 # (n,) VTK type per element
    conn: list[np.ndarray]          # node ids, 0-based, per element type group
    groups: list[tuple[int, np.ndarray]]  # (vtk type, (n, k) connectivity) for writing

    @property
    def dim(self) -> int:
        return 2 if all(t in (5, 9) for t, _ in self.groups) else 3


def _data(node) -> np.ndarray:
    return np.asarray(node[" data"])


def _text(node) -> str:
    return _data(node).tobytes().decode(errors="ignore").strip("\x00 ")


def _label(node) -> str:
    lab = node.attrs.get("label", b"")
    return (lab.tobytes() if hasattr(lab, "tobytes") else bytes(lab)).decode(errors="ignore").strip("\x00 ")


def _read_section(name: str, node) -> Section:
    etype = int(_data(node)[0])
    first, last = (int(v) for v in _data(node["ElementRange"]).ravel())
    conn = _data(node["ElementConnectivity"]).astype(np.int64) - 1
    n = last - first + 1

    if etype in CGNS_TYPES:
        vtk_id, k, _ = CGNS_TYPES[etype]
        groups = [(vtk_id, conn.reshape(n, k))]
        vtk = np.full(n, vtk_id)
    elif etype == CGNS_MIXED:
        # MIXED: each element is [type, nodes...]; offsets in ElementStartOffset (CGNS >= 4)
        offsets = _data(node["ElementStartOffset"]).astype(np.int64) if "ElementStartOffset" in node else None
        raw = conn + 1          # undo the shift for the type codes
        types, rows, pos = [], [], 0
        for i in range(n):
            start = offsets[i] if offsets is not None else pos
            t = int(raw[start])
            if t not in CGNS_TYPES:
                raise ValueError(f"section {name}: unsupported element type {t} in MIXED section")
            k = CGNS_TYPES[t][1]
            types.append(CGNS_TYPES[t][0])
            rows.append(raw[start + 1:start + 1 + k] - 1)
            pos = start + 1 + k
        vtk = np.array(types)
        groups = []
        for t in np.unique(vtk):
            idx = np.nonzero(vtk == t)[0]
            groups.append((int(t), np.vstack([rows[i] for i in idx])))
    else:
        raise ValueError(f"section {name}: unsupported CGNS element type {etype}")
    return Section(name, first, last, vtk, [g for _, g in groups], groups)


@dataclass
class CgnsMesh:
    coords: np.ndarray                      # (n, 3)
    volume: list[Section]
    patches: dict[str, list[Section]]       # boundary name -> surface sections

    @classmethod
    def read(cls, path: str | Path) -> "CgnsMesh":
        with h5py.File(path, "r") as f:
            bases = [f[k] for k in f if _label(f[k]) == "CGNSBase_t"]
            if len(bases) != 1:
                raise ValueError(f"{path}: expected one CGNSBase_t, found {len(bases)}")
            zones = [bases[0][k] for k in bases[0] if _label(bases[0][k]) == "Zone_t"]
            if len(zones) != 1:
                raise ValueError(f"{path}: expected one zone, found {len(zones)} (multi-zone not supported)")
            zone = zones[0]
            gc = zone["GridCoordinates"]
            coords = np.column_stack([_data(gc[f"Coordinate{a}"]) for a in "XYZ"]).astype(float)

            sections = [_read_section(k, zone[k]) for k in zone if _label(zone[k]) == "Elements_t"]
            volume = [s for s in sections if s.dim == 3]
            surface = [s for s in sections if s.dim == 2]

            # group surface sections into boundaries through ZoneBC (element ranges/lists)
            patches: dict[str, list[Section]] = {}
            if "ZoneBC" in zone:
                for bc_name in zone["ZoneBC"]:
                    bc = zone["ZoneBC"][bc_name]
                    if _label(bc) != "BC_t":
                        continue
                    if "PointRange" in bc:
                        lo, hi = (int(v) for v in _data(bc["PointRange"]).ravel())
                        ids = None
                    elif "PointList" in bc:
                        ids = np.unique(_data(bc["PointList"]).ravel())
                        lo, hi = int(ids.min()), int(ids.max())
                    else:
                        continue
                    hits = [s for s in surface if s.first >= lo and s.last <= hi]
                    if ids is not None:
                        hits = [s for s in hits if np.isin(np.arange(s.first, s.last + 1), ids).all()]
                    if hits:
                        patches[bc_name] = hits
            # any surface section not claimed by a BC becomes its own patch
            claimed = {id(s) for secs in patches.values() for s in secs}
            for s in surface:
                if id(s) not in claimed:
                    patches.setdefault(s.name, []).append(s)
        return cls(coords, volume, patches)

    # ------------------------------------------------------------- queries
    def patch_nodes(self, name: str) -> np.ndarray:
        return np.unique(np.concatenate([g.ravel() for s in self.patches[name] for _, g in s.groups]))

    def describe(self, scale: float = 1.0) -> dict[str, dict]:
        out = {}
        for name in self.patches:
            p = self.coords[self.patch_nodes(name)] * scale
            r, za = self.axial(p)
            out[name] = {
                "faces": int(sum(len(s.vtk) for s in self.patches[name])),
                "nodes": len(p),
                "sections": [s.name for s in self.patches[name]],
                "bbox_min": [round(float(v), 6) for v in p.min(axis=0)],
                "bbox_max": [round(float(v), 6) for v in p.max(axis=0)],
                "axial": [round(float(za.min()), 6), round(float(za.max()), 6)],
                "radius": [round(float(r.min()), 6), round(float(r.max()), 6)],
            }
        return out

    axis_origin = np.zeros(3)
    axis_dir = np.array([0.0, 0.0, 1.0])

    def axial(self, pts: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """(r, z) of points about the axis (axis_origin, axis_dir)."""
        a = self.axis_dir / np.linalg.norm(self.axis_dir)
        d = pts - self.axis_origin
        z = d @ a
        r = np.linalg.norm(d - np.outer(z, a), axis=-1)
        return r, z

    def split_walls(self, name: str, hub: str = "Hub", casing: str = "Casing", other: str = "Blade",
                    tol: float = 0.5, dz: float = 1.0, band: float = 3.0) -> dict[str, list[Section]]:
        """
        Split a patch that holds all walls into hub, casing and the rest (blade).
        A face is on the casing (hub) if its centroid radius is within tol of the
        largest (smallest) radius of the patch in its axial bin of width dz.
        Lengths in mesh units. Works because hub and casing are surfaces of
        revolution that bound the passage radially, and the blade tip sits a
        clearance below the casing.

        The blade's axial extent is taken from the faces at least `band` away
        from hub and casing; a face outside that extent (+ band) cannot be on
        the blade and goes to the nearer of hub and casing. This catches wall
        corners the voxel model rounds off at the domain ends, where the radius
        leaves the tolerance within a fraction of a millimetre.
        """
        faces = [(t, g) for s in self.patches[name] for t, g in s.groups]
        r_all, z_all = self.axial(self.coords[self.patch_nodes(name)])
        edges = np.arange(z_all.min(), z_all.max() + dz, dz)
        b = np.clip(np.digitize(z_all, edges) - 1, 0, len(edges) - 1)
        # radial envelope: the largest (smallest) radius of each bin, placed at the
        # z where it occurs and interpolated linearly, so a sloped casing or hub
        # is followed exactly (a bin-wide step would be off by slope * dz)
        order = np.lexsort((r_all, b))
        last = np.r_[np.flatnonzero(np.diff(b[order])), len(order) - 1]
        first = np.r_[0, last[:-1] + 1]
        z_hi, r_hi = z_all[order[last]], r_all[order[last]]
        z_lo, r_lo = z_all[order[first]], r_all[order[first]]
        s_hi, s_lo = np.argsort(z_hi), np.argsort(z_lo)

        per_group = []
        z_blade = [np.inf, -np.inf]
        for t, g in faces:
            rc, zc = self.axial(self.coords[g].mean(axis=1))
            lo = np.interp(zc, z_lo[s_lo], r_lo[s_lo])
            hi = np.interp(zc, z_hi[s_hi], r_hi[s_hi])
            is_cas = rc > hi - tol
            is_hub = (rc < lo + tol) & ~is_cas
            clear = (rc > lo + band) & (rc < hi - band)
            if clear.any():
                z_blade = [min(z_blade[0], zc[clear].min()), max(z_blade[1], zc[clear].max())]
            per_group.append((t, g, zc, rc, lo, hi, is_cas, is_hub))

        out: dict[str, list[tuple[int, np.ndarray]]] = {hub: [], casing: [], other: []}
        moved = 0
        for t, g, zc, rc, lo, hi, is_cas, is_hub in per_group:
            outside = ~is_cas & ~is_hub & ((zc < z_blade[0] - band) | (zc > z_blade[1] + band))
            moved += int(outside.sum())
            near_cas = outside & (hi - rc < rc - lo)
            is_cas = is_cas | near_cas
            is_hub = is_hub | (outside & ~near_cas)
            for tag, mask in ((casing, is_cas), (hub, is_hub), (other, ~is_cas & ~is_hub)):
                if mask.any():
                    out[tag].append((t, g[mask]))
        if moved:
            print(f"  {name}: {moved} faces outside the blade's axial extent "
                  f"[{z_blade[0]:.4g}, {z_blade[1]:.4g}] moved to {hub} / {casing}")
        result = {}
        for tag, groups in out.items():
            if groups:
                vtk = np.concatenate([np.full(len(g), t) for t, g in groups])
                result[tag] = [Section(f"{name}_{tag}", 0, len(vtk) - 1, vtk, [g for _, g in groups], groups)]
        return result

    # --------------------------------------------------------------- write
    def markers(self, patch_map: dict | None = None) -> dict[str, list[tuple[int, np.ndarray]]]:
        """
        Surface faces grouped into SU2 markers: {marker: [(vtk type, (n, k) 0-based conn)]}.
        patch_map: {cgns patch: marker name} or {cgns patch: {"split_radial": {...}}};
        patches not in the map keep their name; patches mapping to one name are merged.
        """
        patch_map = patch_map or {}
        unknown = set(patch_map) - set(self.patches)
        if unknown:
            raise KeyError(f"patch map names patches not in the mesh: {sorted(unknown)}")
        out: dict[str, list[tuple[int, np.ndarray]]] = {}
        # patches sharing one split rule are split together: the radial envelope must see
        # every wall (a mesher may write hub, casing and blades as separate patches)
        split_groups: dict[str, tuple[dict, list[str]]] = {}
        for name, secs in self.patches.items():
            target = patch_map.get(name, name)
            if isinstance(target, dict):
                rule = target.get("split_radial", target.get("split_walls"))
                if rule is None:
                    raise KeyError(f"patch {name}: unknown rule {list(target)} (split_radial)")
                key = json.dumps(rule, sort_keys=True)
                split_groups.setdefault(key, (dict(rule), []))[1].append(name)
            else:
                out.setdefault(target, []).extend(g for sec in secs for g in sec.groups)
        for rule, names in split_groups.values():
            if len(names) > 1:
                merged = "+".join(names)
                self.patches[merged] = [s for n in names for s in self.patches[n]]
            else:
                merged = names[0]
            for tag, parts in self.split_walls(merged, **rule).items():
                out.setdefault(tag, []).extend(g for p in parts for g in p.groups)
                print(f"  {merged} -> {tag}: {sum(len(p.vtk) for p in parts)} faces")
        return out

    def write_cgns(self, src: str | Path, dst: str | Path, patch_map: dict | None = None,
                   scale: float = 1.0) -> list[str]:
        """
        Copy the CGNS file src to dst with coordinates scaled and the surface
        sections replaced by one MIXED section per marker, named as the marker
        (SU2 takes marker names from section names). The volume sections are
        kept as they are. ZoneBC is removed: it referenced the old sections and
        SU2 does not use it. Returns the marker names written.
        """
        markers = self.markers(patch_map)
        shutil.copyfile(src, dst)
        with h5py.File(dst, "r+") as f:
            base = next(f[k] for k in f if _label(f[k]) == "CGNSBase_t")
            zone = next(base[k] for k in base if _label(base[k]) == "Zone_t")
            for a in "XYZ":
                node = zone["GridCoordinates"][f"Coordinate{a}"][" data"]
                node[...] = node[...] * scale
            for k in list(zone):
                if _label(zone[k]) == "Elements_t" and _read_dim(zone[k]) == 2:
                    del zone[k]
            if "ZoneBC" in zone:
                del zone["ZoneBC"]
            next_id = max(int(_data(zone[k]["ElementRange"]).ravel()[1])
                          for k in zone if _label(zone[k]) == "Elements_t") + 1
            vtk_to_cgns = {v[0]: c for c, v in CGNS_TYPES.items()}
            for tag, groups in markers.items():
                if tag in zone:
                    raise KeyError(f"marker name {tag} clashes with an existing CGNS node")
                rows = [np.hstack([np.full((len(g), 1), vtk_to_cgns[t]), g + 1]) for t, g in groups]
                n = sum(len(r) for r in rows)
                conn = np.concatenate([r.ravel() for r in rows]).astype(np.int64)
                sizes = np.concatenate([np.full(len(r), r.shape[1]) for r in rows])
                offsets = np.concatenate([[0], np.cumsum(sizes)]).astype(np.int64)
                sec = _new_node(zone, tag, "Elements_t", "I4", np.array([CGNS_MIXED, 0], np.int32))
                _new_node(sec, "ElementRange", "IndexRange_t", "I8", np.array([next_id, next_id + n - 1], np.int64))
                _new_node(sec, "ElementConnectivity", "DataArray_t", "I8", conn)
                _new_node(sec, "ElementStartOffset", "DataArray_t", "I8", offsets)
                next_id += n
        return list(markers)


def _read_dim(node) -> int:
    t = int(_data(node)[0])
    if t in CGNS_TYPES:
        return CGNS_TYPES[t][2]
    if t == CGNS_MIXED:     # dimension of the first element
        first = int(_data(node["ElementConnectivity"])[0])
        return CGNS_TYPES[first][2]
    raise ValueError(f"unsupported CGNS element type {t}")


def _new_node(parent, name: str, label: str, dtype: str, data: np.ndarray):
    """Create a CGNS/HDF5 node (group with name/label/type/flags attributes and a ' data' set)."""
    g = parent.create_group(name, track_order=True)   # cgnslib reads children in creation order
    if len(name) > 32:
        raise ValueError(f"CGNS node name '{name}' is longer than 32 characters")
    # fixed-width, null-terminated strings, as cgnslib writes them
    g.attrs.create("name", np.bytes_(name), dtype="S33")
    g.attrs.create("label", np.bytes_(label), dtype="S33")
    g.attrs.create("type", np.bytes_(dtype), dtype="S3")
    g.attrs["flags"] = np.array([1], np.int32)
    g.create_dataset(" data", data=data)
    return g


# -------------------------------------------------------- queries for su2_config
def mesh_markers(path: str | Path) -> list[str]:
    """Marker names SU2 will see in a CGNS mesh (one per surface section)."""
    with h5py.File(path, "r") as f:
        base = next(f[k] for k in f if _label(f[k]) == "CGNSBase_t")
        zone = next(base[k] for k in base if _label(base[k]) == "Zone_t")
        return [k.replace(" ", "") for k in zone if _label(zone[k]) == "Elements_t" and _read_dim(zone[k]) == 2]


def mesh_marker_coords(path: str | Path, tags: list[str]) -> dict[str, np.ndarray]:
    """Node coordinates of the named markers of a CGNS mesh: {tag: (n, 3)}."""
    mesh = CgnsMesh.read(path)
    by_section = {s.name.replace(" ", ""): s for secs in mesh.patches.values() for s in secs}
    missing = set(tags) - set(by_section)
    if missing:
        raise KeyError(f"{path}: markers not found: {sorted(missing)}")
    out = {}
    for tag in tags:
        nodes = np.unique(np.concatenate([g.ravel() for _, g in by_section[tag].groups]))
        out[tag] = mesh.coords[nodes]
    return out


# cell faces by VTK type: (triangles, quads), local node ids (CGNS = VTK order)
_CELL_FACES = {
    10: ([(0, 1, 2), (0, 1, 3), (1, 2, 3), (0, 2, 3)], []),
    14: ([(0, 1, 4), (1, 2, 4), (2, 3, 4), (3, 0, 4)], [(0, 1, 2, 3)]),
    13: ([(0, 1, 2), (3, 4, 5)], [(0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5)]),
    12: ([], [(0, 1, 2, 3), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)]),
}


def check_boundary(mesh: "CgnsMesh") -> dict:
    """
    Compare the true mesh boundary (cell faces used by one cell) with the patch
    faces. Reports boundary faces in no patch (SU2 would leave them without a
    BC), patch faces that are not on the boundary, faces in several patches,
    and faces shared by more than two cells (non-manifold).
    """
    report = {}
    for k in (3, 4):
        cell_faces = [g[:, list(f)] for s in mesh.volume for t, g in s.groups
                      for f in _CELL_FACES[t][0 if k == 3 else 1]]
        if cell_faces:          # a mesh may have no faces of this kind (e.g. tets only: no quads)
            u, c = np.unique(np.sort(np.vstack(cell_faces), axis=1), axis=0, return_counts=True)
        else:
            u, c = np.empty((0, k), np.int64), np.empty(0, np.int64)
        boundary = u[c == 1]
        patch = [np.sort(g, axis=1) for secs in mesh.patches.values() for s in secs
                 for _, g in s.groups if g.shape[1] == k]
        patch = np.vstack(patch) if patch else np.empty((0, k), np.int64)
        view = lambda a: np.ascontiguousarray(a).view(np.dtype((np.void, a.dtype.itemsize * k))).ravel()
        vb, vp = view(boundary), view(patch)
        _, dup = np.unique(vp, return_counts=True)
        report[f"{k}-node"] = {"boundary_faces": len(boundary), "patch_faces": len(patch),
                               "unassigned": int((~np.isin(vb, vp)).sum()),
                               "patch_faces_not_on_boundary": int((~np.isin(vp, vb)).sum()),
                               "faces_in_several_patches": int((dup > 1).sum()),
                               "faces_shared_by_more_than_2_cells": int((c > 2).sum())}
    report["ok"] = all(v["unassigned"] == v["patch_faces_not_on_boundary"] == v["faces_in_several_patches"]
                       == v["faces_shared_by_more_than_2_cells"] == 0 for v in report.values())
    return report


def prepare(src, dst, patch_map=None, scale=1.0, axis_origin=None, axis_dir=None, check=True) -> dict:
    """Library entry point: write dst from src; returns {"markers": [...], "check": {...}}."""
    mesh = CgnsMesh.read(src)
    if axis_origin is not None:
        mesh.axis_origin = np.asarray(axis_origin, float)
    if axis_dir is not None:
        mesh.axis_dir = np.asarray(axis_dir, float)
    tags = mesh.write_cgns(src, dst, patch_map, scale)
    out = {"markers": tags, "scale": scale, "patch_map": patch_map}
    if check:
        out["check"] = check_boundary(CgnsMesh.read(dst))
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cgns")
    ap.add_argument("out", nargs="?", help="output CGNS mesh for SU2")
    ap.add_argument("--map", "--patch-map", dest="map", help='JSON {"patches": {patch: name | {rule: {...}}}}')
    ap.add_argument("--name", action="append", default=[], metavar="PATCH=MARKER",
                    help="rename one patch (repeatable; added to --map)")
    ap.add_argument("--scale", type=float, default=1.0, help="coordinate scale (0.001: mm -> m; default 1)")
    ap.add_argument("--axis-origin", type=float, nargs=3, default=None, metavar=("X", "Y", "Z"))
    ap.add_argument("--axis-dir", type=float, nargs=3, default=None, metavar=("X", "Y", "Z"))
    ap.add_argument("--list", action="store_true", help="list patches with their extent and exit")
    ap.add_argument("--check", action="store_true", help="check every boundary face is in exactly one patch and exit")
    ap.add_argument("--report", help="write the result (markers, boundary check) as JSON here")
    args = ap.parse_args()

    mesh = CgnsMesh.read(args.cgns)
    if args.axis_origin:
        mesh.axis_origin = np.asarray(args.axis_origin, float)
    if args.axis_dir:
        mesh.axis_dir = np.asarray(args.axis_dir, float)
    print(f"{args.cgns}: {len(mesh.coords)} nodes, {sum(len(s.vtk) for s in mesh.volume)} cells, "
          f"{len(mesh.patches)} patches")
    if args.check:
        rep = check_boundary(mesh)
        print(json.dumps(rep, indent=2))
        return 0 if rep["ok"] else 1
    if args.list or not args.out:
        print(json.dumps(mesh.describe(), indent=2))
        return 0
    patch_map = dict(json.loads(Path(args.map).read_text())["patches"]) if args.map else {}
    for n in args.name:
        k, v = n.split("=", 1)
        patch_map[k] = v
    res = prepare(args.cgns, args.out, patch_map or None, args.scale, args.axis_origin, args.axis_dir)
    print(f"wrote {args.out} with markers {res['markers']}")
    print("boundary check:", "OK" if res["check"]["ok"] else json.dumps(res["check"], indent=2))
    if args.report:
        Path(args.report).write_text(json.dumps(res, indent=1))
    return 0 if res["check"]["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
