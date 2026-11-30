"""Offline tests of flatone's command line: nothing here downloads data or needs a
CAVE token. The CAVE, CloudVolume and pcg_skel steps run against stand-in modules."""

import re
import sys
import types
from pathlib import Path

import matplotlib as mpl
import numpy as np
import pytest
import skeliner as sk

from flatone import cli

SEG_ID = 1


# --------------------------------------------------------------------------- #
# fixtures
# --------------------------------------------------------------------------- #
@pytest.fixture(scope="module")
def cell_mesh(tmp_path_factory) -> Path:
    """A synthetic cell in nm, inside the maps' lattice: a 4 µm sphere with three
    0.8 µm wide, 30 µm long tubes reaching out of it."""
    trimesh = pytest.importorskip("trimesh")
    parts = [trimesh.creation.icosphere(subdivisions=3, radius=4_000.0)]
    for angle in (0.0, 2.1, 4.2):
        tube = trimesh.creation.cylinder(radius=400.0, height=30_000.0, sections=12)
        tube.apply_transform(
            trimesh.transformations.rotation_matrix(np.pi / 2, [0, 1, 0])
        )
        tube.apply_translation([17_000.0, 0.0, 0.0])
        tube.apply_transform(trimesh.transformations.rotation_matrix(angle, [0, 0, 1]))
        parts.append(tube)
    cell = trimesh.boolean.union(parts)
    cell.apply_translation([600_000.0, 600_000.0, 45_000.0])
    vertices, faces = trimesh.remesh.subdivide_to_size(
        cell.vertices, cell.faces, max_edge=600.0
    )
    path = tmp_path_factory.mktemp("cell") / "mesh.obj"
    sk.io.save_mesh(sk.Mesh(vertices, faces), path)
    return path


@pytest.fixture(scope="module")
def j2() -> dict:
    return cli._load_global_mapping("j2")


@pytest.fixture
def cell_dir(tmp_path, cell_mesh) -> Path:
    """An output folder holding the cell's mesh, as `fetch_mesh` leaves it."""
    folder = tmp_path / str(SEG_ID)
    folder.mkdir()
    (folder / "mesh.obj").write_bytes(cell_mesh.read_bytes())
    return folder


def _module(name: str, **attrs) -> types.ModuleType:
    module = types.ModuleType(name)
    for key, value in attrs.items():
        setattr(module, key, value)
    return module


class _Untouchable:
    """A stand-in for a network client that fails the test when created."""

    def __init__(self, *args, **kwargs):
        raise AssertionError("a cached step created a network client")


class _Client:
    """A CAVEclient stand-in that already holds a token."""

    def __init__(self, *args, **kwargs):
        self.auth = types.SimpleNamespace(token="token")


# --------------------------------------------------------------------------- #
# maps
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("flavour", ["j1", "j2"])
def test_flavour_resolves_to_the_newest_shipped_map(flavour):
    path = cli._resolve_mapping_file(flavour)
    match = cli._MAPPING_RE.match(path.name)
    assert match is not None
    assert match.group("flavour") == flavour
    dates = [
        m.group("date")
        for p in path.parent.iterdir()
        if (m := cli._MAPPING_RE.match(p.name)) and m.group("flavour") == flavour
    ]
    assert match.group("date") == max(dates)


def test_mapping_path_errors(tmp_path):
    with pytest.raises(FileNotFoundError):
        cli._resolve_mapping_file(tmp_path / "missing.npz")
    with pytest.raises(ValueError, match="Unrecognised"):
        cli._resolve_mapping_file("j3")


def test_mapping_path_expands_the_home_folder(tmp_path, monkeypatch):
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("USERPROFILE", str(tmp_path))
    (tmp_path / "map.npz").write_bytes(b"")
    assert cli._resolve_mapping_file("~/map.npz") == (tmp_path / "map.npz").resolve()


def test_shipped_map_loads_without_pickle(j2):
    path = cli._resolve_mapping_file("j2")
    with np.load(path, allow_pickle=False) as stored:
        assert "mapped_on" in stored.files
    assert isinstance(j2["provenance"], dict)
    assert "pywarper" in j2["provenance"]


def test_map_from_before_pywarper_03_still_loads(tmp_path):
    path = tmp_path / "global_map_j2_20250101.npz"
    meta = np.empty((), dtype=object)
    meta[()] = {"mapped_at": "2025-01-01 00:00:00", "pywarper_version": "0.2.3"}
    np.savez(path, mapped_on=np.zeros((4, 2)), conformal_jump=np.array(2), meta=meta)
    mapping = cli._load_global_mapping(path)
    assert mapping["meta"].item()["pywarper_version"] == "0.2.3"
    assert mapping["mapped_on"].shape == (4, 2)


# --------------------------------------------------------------------------- #
# file helpers
# --------------------------------------------------------------------------- #
def test_swc_indexing_becomes_one_based(tmp_path):
    swc = tmp_path / "skeleton-cave.swc"
    swc.write_text("# header\n0 1 0 0 0 1 -1\n1 3 1 0 0 1 0\n2 3 2 0 0 1 1\n")
    cli._fix_swc_indexing(swc)
    assert swc.read_text().splitlines() == [
        "# header",
        "1 1 0 0 0 1 -1",
        "2 3 1 0 0 1 1",
        "3 3 2 0 0 1 2",
    ]


def test_atomic_write_replaces_the_file(tmp_path):
    path = tmp_path / "out.txt"
    path.write_text("old")
    with cli._atomic(path) as tmp:
        assert tmp.suffix == path.suffix
        tmp.write_text("new")
    assert path.read_text() == "new"
    assert list(tmp_path.iterdir()) == [path]


def test_atomic_write_keeps_the_old_file_on_error(tmp_path):
    path = tmp_path / "out.txt"
    path.write_text("old")
    with pytest.raises(RuntimeError), cli._atomic(path) as tmp:
        tmp.write_text("half")
        raise RuntimeError
    assert path.read_text() == "old"
    assert list(tmp_path.iterdir()) == [path]


# --------------------------------------------------------------------------- #
# downloads, against stand-ins
# --------------------------------------------------------------------------- #
def test_cached_downloads_create_no_client(tmp_path, monkeypatch):
    for name in ("caveclient", "cloudvolume", "pcg_skel"):
        monkeypatch.setitem(
            sys.modules,
            name,
            _module(
                name,
                CAVEclient=_Untouchable,
                CloudVolume=_Untouchable,
                pcg_skeleton=_Untouchable,
            ),
        )
    (tmp_path / "mesh.obj").write_text("v 0 0 0\n")
    (tmp_path / "skeleton-cave.swc").write_text("1 1 0 0 0 1 -1\n")
    assert cli.fetch_mesh(SEG_ID, tmp_path, False, False) == tmp_path / "mesh.obj"
    swc = cli.fetch_cave_skeleton(SEG_ID, tmp_path, False, False)
    assert swc == tmp_path / "skeleton-cave.swc"


def test_mesh_download_is_written_whole(tmp_path, monkeypatch):
    calls = []

    class _Volume:
        def __init__(self, url, **kwargs):
            calls.append(url)
            self.mesh = types.SimpleNamespace(get=self._get)

        @staticmethod
        def _get(seg_id, remove_duplicate_vertices):
            assert remove_duplicate_vertices
            return {seg_id: types.SimpleNamespace(to_obj=lambda: b"v 1 2 3\n")}

    monkeypatch.setitem(
        sys.modules, "caveclient", _module("caveclient", CAVEclient=_Client)
    )
    monkeypatch.setitem(
        sys.modules, "cloudvolume", _module("cloudvolume", CloudVolume=_Volume)
    )
    path = cli.fetch_mesh(SEG_ID, tmp_path, False, True)
    assert path.read_bytes() == b"v 1 2 3\n"
    assert len(calls) == 1
    assert sorted(p.name for p in tmp_path.iterdir()) == ["mesh.obj"]


def test_cave_skeleton_download_is_rooted_and_one_based(tmp_path, monkeypatch):
    seen = {}

    class _Skeleton:
        def export_to_swc(self, path):
            Path(path).write_text("0 1 0 0 0 1 -1\n1 3 1 0 0 1 0\n")

    def pcg_skeleton(**kwargs):
        seen.update(kwargs)
        return _Skeleton()

    monkeypatch.setitem(
        sys.modules, "caveclient", _module("caveclient", CAVEclient=_Client)
    )
    monkeypatch.setitem(
        sys.modules, "pcg_skel", _module("pcg_skel", pcg_skeleton=pcg_skeleton)
    )
    path = cli.fetch_cave_skeleton(
        SEG_ID, tmp_path, False, True, soma_pos=[1, 2, 3], root_point_resolution=None
    )
    assert path.read_text().splitlines() == ["1 1 0 0 0 1 -1", "2 3 1 0 0 1 1"]
    assert seen["root_point"] == [1, 2, 3]
    assert seen["root_point_resolution"] == [16, 16, 40]
    assert sorted(p.name for p in tmp_path.iterdir()) == ["skeleton-cave.swc"]


# --------------------------------------------------------------------------- #
# skeleton → warp → figures
# --------------------------------------------------------------------------- #
def test_direct_route_skeleton_warp_and_figures(cell_dir, j2):
    npz = cli.build_skeleton(cell_dir / "mesh.obj", cell_dir, SEG_ID, direct=True)
    skel = sk.io.load_skeleton_npz(npz)
    assert len(skel.nodes) > 10
    assert skel.meta["unit"] == "μm"
    assert skel.meta["track"] == "direct"

    rc = dict(mpl.rcParams)
    cli.warp_skeleton(
        npz, cell_dir, SEG_ID, j2, z_profile_extent=[-25.0, 40.0], map_name="map.npz"
    )
    assert dict(mpl.rcParams) == rc
    for name in (
        "skeleton.swc",
        "skeleton.png",
        "skeleton_warped.swc",
        "skeleton_warped.npz",
        "skeleton_warped.png",
        "strat_profile.png",
    ):
        assert (cell_dir / name).stat().st_size > 0
    assert not list(cell_dir.glob(".tmp-*"))

    warped = sk.io.load_skeleton_npz(cell_dir / "skeleton_warped.npz")
    assert warped.meta["map"] == "map.npz"
    assert np.isfinite(warped.nodes).all()
    assert "coverage" in warped.extra
    assert warped.extra["z_profiles"]["length"]["extent"] == [-25.0, 40.0]


def test_reused_outputs_say_what_made_them(cell_dir, j2, capsys):
    npz = cli.build_skeleton(cell_dir / "mesh.obj", cell_dir, SEG_ID, direct=True)
    cli.warp_skeleton(npz, cell_dir, SEG_ID, j2, map_name="map.npz")
    capsys.readouterr()

    cli.build_skeleton(cell_dir / "mesh.obj", cell_dir, SEG_ID, direct=True)
    cli.warp_skeleton(npz, cell_dir, SEG_ID, j2, map_name="map.npz")
    assert "Note" not in capsys.readouterr().out

    cli.build_skeleton(cell_dir / "mesh.obj", cell_dir, SEG_ID, direct=False)
    out = capsys.readouterr().out
    assert "route direct (this run: preproc)" in out
    assert "--overwrite-skeleton" in out

    cli.warp_skeleton(npz, cell_dir, SEG_ID, j2, map_name="other.npz")
    out = capsys.readouterr().out
    assert "map map.npz (this run: other.npz)" in out
    assert "--overwrite-profile" in out


def test_single_node_skeleton_is_saved_without_figures(tmp_path, j2, capsys):
    centre = np.array([600.0, 600.0, 45.0])
    skel = sk.Skeleton(
        nodes=centre[None, :],
        radii={"median": np.array([4.0])},
        edges=np.empty((0, 2), dtype=np.int64),
        ntype=np.array([1], dtype=np.int8),
        soma=sk.Soma(center=centre, axes=np.array([4.0, 4.0, 4.0]), R=np.eye(3)),
        node2verts=[np.array([0])],  # as skeletonize leaves it: node → mesh vertices
        meta={"unit": "μm"},
    )
    npz = tmp_path / "skeleton.npz"
    skel.to_npz(npz)
    assert len(sk.io.load_skeleton_npz(npz).nodes) == 1
    cli.warp_skeleton(npz, tmp_path, SEG_ID, j2)
    assert "single node" in capsys.readouterr().out
    assert (tmp_path / "skeleton_warped.npz").exists()
    assert not (tmp_path / "strat_profile.png").exists()


# --------------------------------------------------------------------------- #
# command line
# --------------------------------------------------------------------------- #
def test_pipeline_runs_offline_from_the_command_line(cell_dir, monkeypatch, capsys):
    (cell_dir / "skeleton-cave.swc").write_text("1 1 0 0 0 1 -1\n")
    argv = ["flatone", str(SEG_ID), "--output-dir", str(cell_dir.parent), "--direct"]
    monkeypatch.setattr(sys, "argv", [*argv, "--soma-init-guess", "z", "min"])
    cli.main()
    assert "Note: ignoring" not in capsys.readouterr().out
    assert len(sk.io.load_skeleton_npz(cell_dir / "skeleton.npz").nodes) > 10
    assert (cell_dir / "strat_profile.png").exists()
    warped = sk.io.load_skeleton_npz(cell_dir / "skeleton_warped.npz", mesh=False)
    assert re.fullmatch(r"global_map_j2_\d{8}\.npz", warped.meta["map"])

    monkeypatch.setattr(sys, "argv", [*argv[:4], "--soma-threshold", "90"])
    cli.main()
    assert "Note: ignoring --soma-threshold" in capsys.readouterr().out


def test_version(monkeypatch, capsys):
    monkeypatch.setattr(sys, "argv", ["flatone", "-v"])
    cli.main()
    assert capsys.readouterr().out.strip() == cli.__version__


def test_view3d_hands_every_cell_to_the_viewer(cell_dir, monkeypatch):
    cli.build_skeleton(cell_dir / "mesh.obj", cell_dir, SEG_ID, direct=True)
    received = {}

    def view3d(skels, meshes, **kwargs):
        received.update(skels=skels, meshes=meshes, **kwargs)

    monkeypatch.setattr(sk, "view3d", view3d)
    args = cli._build_viewer_parser().parse_args(
        ["--output-dir", str(cell_dir.parent), "--port", "9001", "--no-browser"]
    )
    cli.run_3dviewer(
        args.seg_ids,
        args.output_dir,
        warped=args.warped,
        host=args.host,
        port=args.port,
        no_browser=args.no_browser,
    )
    assert len(received["skels"]) == len(received["meshes"]) == 1
    assert received["scale"] == (1, 1e-3)
    assert received["mesh_color"] == "same"
    assert (received["host"], received["port"], received["no_browser"]) == (
        "127.0.0.1",
        9001,
        True,
    )
