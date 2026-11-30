import argparse
import io
import json
import os
import re
import sys
import warnings
from collections.abc import Iterator
from contextlib import contextmanager, redirect_stdout
from importlib import resources
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path
from typing import Final

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import skeliner as sk
from pywarper import layers
from pywarper.warpers import warp_mesh as warp_mesh_fn
from pywarper.warpers import warp_skeleton as warp_skeleton_fn

warnings.filterwarnings("ignore", message="urllib3.*doesn't match a supported version")

try:
    __version__ = version("flatone")
except PackageNotFoundError:
    __version__ = "unknown"

_MAPPING_RE: Final = re.compile(r"^global_map_(?P<flavour>j\d)_(?P<date>\d{8})\.npz$")
#: depth window of the profiles and their figure, µm (ON band 0, OFF band 12)
_Z_PROFILE_EXTENT: Final = (-25.0, 40.0)


@contextmanager
def _atomic(path: Path) -> Iterator[Path]:
    """A temporary path beside *path* (same suffix) to write to: it replaces
    *path* when the block ends without an error, and is removed otherwise, so
    *path* only ever holds a complete file."""
    tmp = path.with_name(f".tmp-{path.name}")
    try:
        yield tmp
        os.replace(tmp, path)
    finally:
        tmp.unlink(missing_ok=True)


def _resolve_mapping_file(selector: str | Path) -> Path:
    """
    Turn *selector* into a concrete ``Path`` to a mapping file.

    Parameters
    ----------
    selector
        • 'j1' or 'j2'  →  pick the latest matching file shipped in
          ``flatone/cached/`` (by date suffix).
        • a path to a ``.npz`` file → that file; it must exist.

    Returns
    -------
    pathlib.Path
        Path to the .npz file.

    Raises
    ------
    FileNotFoundError
        If no suitable file is found.
    ValueError
        If *selector* is neither a flavour nor a ``.npz`` path.
    """
    sel = str(selector)

    # explicit path ----------------------------------------------------------
    p = Path(sel).expanduser()
    if p.suffix == ".npz":
        if not p.exists():
            raise FileNotFoundError(f"No mapping file at {p}")
        return p.resolve()

    # j-flavour --------------------------------------------------------------
    if sel in {"j1", "j2"}:
        cached = resources.files("flatone").joinpath("cached")
        # collect all matching files, keep the newest by date
        candidates: list[tuple[str, Path]] = []
        for file in cached.iterdir():
            m = _MAPPING_RE.match(file.name)
            if m and m.group("flavour") == sel:
                candidates.append((m.group("date"), file))
        if not candidates:
            raise FileNotFoundError(
                f"No global mapping with flavour '{sel}' found in flatone/cached"
            )
        return max(candidates, key=lambda t: t[0])[1]

    # fallthrough ------------------------------------------------------------
    raise ValueError(
        f"Unrecognised mapping selector '{selector}'. "
        "Use 'j1', 'j2', or a path to a .npz file."
    )


def _load_global_mapping(selector: str | Path = "j2", verbose: bool = False) -> dict:
    """Load a global map: one shipped with flatone ('j1', 'j2') or a map file."""
    path = _resolve_mapping_file(selector)
    if verbose:
        print(f"Global map: {path.name}\n")
    try:
        return layers.load_map(path)
    except json.JSONDecodeError:
        # maps written before pywarper 0.3 store their meta as a pickled dict
        with np.load(path, allow_pickle=True) as z:
            return {k: z[k] for k in z.files}


def _build_token_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="flatone add-token",
        description="Save a CAVEclient token for future sessions",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument("token", help="token string obtained from the DAF portal")
    return p


def _prompt_for_token(client) -> None:
    """
    If the user has no token, show CaveClient’s instructions *minus* steps 3a/3b
    and inject a Flatone-specific step 3.  Exits the program afterward.
    """
    if client.auth.token is not None:
        return

    print("No CAVEclient token found.\n")
    # Capture CaveClient’s standard instructions without hard-coding them
    buf = io.StringIO()
    with redirect_stdout(buf):
        client.auth.get_new_token()
    cave_text = buf.getvalue().splitlines()

    # Drop CaveClient’s “3a” and “3b” lines
    filtered = [
        ln
        for ln in cave_text
        if not re.match(r"\s*3[ab]\)", ln)  # remove 3a/3b
        and not re.match(r"\s*or\s*$", ln, re.IGNORECASE)  # remove “or”
    ]

    # Insert our own single step 3 right after step 2
    for idx, ln in enumerate(filtered):
        if re.match(r"\s*2\)", ln):
            filtered.insert(idx + 1, "                3) Add it to `flatone` with:")
            filtered.insert(idx + 2, "                       flatone add-token <TOKEN>")
            break

    # Re-print the modified message and quit
    print("\n".join(filtered))
    raise SystemExit


# ---------- pure functions ------------------------------------------------- #


def fetch_mesh(seg_id: int, outdir: Path, verbose: bool, overwrite: bool) -> Path:
    """Download → dedupe → save OBJ mesh; return path."""
    mesh_path = outdir / "mesh.obj"
    if not overwrite and mesh_path.exists():
        if verbose:
            print(f"Mesh for segment {seg_id} already exists at: ")
            print(f"  {mesh_path}\n")
        return mesh_path

    # check caveclient credentials before proceeding
    from caveclient import CAVEclient
    from cloudvolume import CloudVolume

    client = CAVEclient()
    _prompt_for_token(client)

    if verbose:
        print(f"Fetching mesh for segment {seg_id} …")
    cv = CloudVolume(
        "graphene://middleauth+https://minnie.microns-daf.com/segmentation/table/stroeh_mouse_retina/",
        use_https=True,
        progress=True,
    )
    mesh = cv.mesh.get(seg_id, remove_duplicate_vertices=True)[seg_id]
    with _atomic(mesh_path) as tmp:
        tmp.write_bytes(mesh.to_obj())
    if verbose:
        print("Saved mesh to:")
        print(f"  {mesh_path}\n")
    return mesh_path


_DEFAULT_DATASTACK: Final = "stroeh_mouse_retina"


def _fix_swc_indexing(swc_path: Path) -> None:
    """Convert 0-indexed SWC (meshparty convention) to standard 1-indexed."""
    lines: list[str] = []
    for raw in swc_path.read_text().splitlines():
        if raw.startswith("#") or not raw.strip():
            lines.append(raw)
            continue
        parts = raw.split()
        parts[0] = str(int(parts[0]) + 1)  # id: 0-based → 1-based
        parent = int(parts[6])
        parts[6] = str(parent + 1 if parent >= 0 else -1)  # parent
        lines.append(" ".join(parts))
    swc_path.write_text("\n".join(lines) + "\n")


def fetch_cave_skeleton(
    seg_id: int,
    outdir: Path,
    verbose: bool,
    overwrite: bool,
    soma_pos: list[int] | None = None,
    root_point_resolution: list[int] | None = None,
) -> Path:
    """Download CAVE skeleton via pcg_skel and save as SWC; return path."""
    swc_path = outdir / "skeleton-cave.swc"
    if not overwrite and swc_path.exists():
        if verbose:
            print(f"CAVE skeleton for segment {seg_id} already exists at:")
            print(f"  {swc_path}\n")
        return swc_path

    import pcg_skel
    from caveclient import CAVEclient

    client = CAVEclient(_DEFAULT_DATASTACK)
    _prompt_for_token(client)

    if verbose:
        print(f"Fetching CAVE skeleton for segment {seg_id} …")

    kw: dict = {"root_id": seg_id, "client": client}
    if soma_pos is not None:
        kw.update(
            root_point=soma_pos,
            root_point_resolution=root_point_resolution or [16, 16, 40],
            collapse_soma=True,
            collapse_radius=7500,
        )

    skel = pcg_skel.pcg_skeleton(**kw)
    with _atomic(swc_path) as tmp:
        skel.export_to_swc(str(tmp))
        # meshparty writes 0-indexed SWC; convert to standard 1-indexed
        _fix_swc_indexing(tmp)

    if verbose:
        print("Saved CAVE skeleton to:")
        print(f"  {swc_path}\n")
    return swc_path


_META_LABELS: Final = {
    "skeliner_version": "skeliner",
    "pywarper_version": "pywarper",
    "track": "route",
    "map": "map",
    "skeletonized_at": "skeleton from",
}


def _stale_note(npz_path: Path, flag: str, expected: dict) -> None:
    """Print a note when the cached skeleton at *npz_path* was not made the way
    this run would make it; *expected* maps its meta keys to this run's values."""
    if not npz_path.exists():
        return
    meta = sk.io.load_skeleton_npz(npz_path, mesh=False).meta
    differ = [
        f"{_META_LABELS.get(key, key)} {meta.get(key, 'unrecorded')} "
        f"(this run: {value})"
        for key, value in expected.items()
        if meta.get(key) != value
    ]
    if differ:
        print(
            f"Note: {npz_path.name} was made with {'; '.join(differ)}. "
            f"Rerun with {flag} to rebuild it.\n"
        )


def build_skeleton(
    mesh_path: Path,
    outdir: Path,
    seg_id: int,
    *,
    direct: bool = False,
    soma_point: list[float] | None = None,
    soma_threshold: float = 99.9,
    soma_distance_factor: float = 4.0,
    soma_init_guess_axis: str = "z",
    soma_init_guess_mode: str = "min",
    verbose: bool = False,
    overwrite: bool = False,
) -> Path:
    """Skeletonise mesh, save SWC, NPZ & preview PNG; return NPZ path.

    By default the mesh is preprocessed first (``sk.preprocess``: cleaned surface,
    soma, organelles and neurites) and skeletonised with those components;
    *soma_point* (nm), when given, tells the preprocessing where the soma is.
    With ``direct=True`` the raw mesh is skeletonised as it is, the route the
    ``soma_threshold``, ``soma_distance_factor`` and ``soma_init_guess_*`` options
    tune.
    """
    swc_path = outdir / "skeleton.swc"
    npz_path = outdir / "skeleton.npz"
    preview = outdir / "skeleton.png"

    if not overwrite and npz_path.exists() and preview.exists():
        if verbose:
            print(f"Skeleton for segment {seg_id} already exists at:")
            print(f"  {swc_path}\n")
            print(f"  {npz_path}\n")
        _stale_note(
            npz_path,
            "--overwrite-skeleton",
            {
                "skeliner_version": _dist_version("skeliner"),
                "track": "direct" if direct else "preproc",
            },
        )
        return npz_path

    mesh = sk.io.load_mesh(mesh_path)  # nm
    if direct:
        if verbose:
            print("Skeletonising the raw mesh …")
        skel = sk.skeletonize(
            mesh,
            soma_radius_percentile_threshold=soma_threshold,
            soma_radius_distance_factor=soma_distance_factor,
            soma_init_guess_axis=soma_init_guess_axis,
            soma_init_guess_mode=soma_init_guess_mode,
            verbose=verbose,
            id=seg_id,
        )  # nm
    else:
        if verbose:
            print("Preprocessing and skeletonising …")
        soma = None if soma_point is None else np.asarray(soma_point, dtype=float)
        mesh, components = sk.preprocess(mesh, soma=soma, compact=True, verbose=verbose)
        skel = sk.skeletonize(
            mesh, components, unit="nm", id=seg_id, verbose=verbose
        )  # nm

    fig, _ = sk.plot3v(
        skel,
        mesh,
        scale=1e-3,
        unit="μm",
        title=f"{seg_id}",
        color_by="ntype",
        skel_cmap="Set2",
    )
    with _atomic(preview) as tmp:
        fig.savefig(tmp, dpi=300, bbox_inches="tight")
    plt.close(fig)

    skel.convert_unit(target_unit="μm")
    with _atomic(swc_path) as tmp:
        skel.to_swc(tmp)
    with _atomic(npz_path) as tmp:
        skel.to_npz(tmp)
    if verbose:
        print("Saved skeleton and plot to: ")
        print(f"  {swc_path}")
        print(f"  {npz_path}")
        print(f"  {preview}")
        print("\n")
    return npz_path


def warp_skeleton(
    skel_path: Path,
    outdir: Path,
    seg_id: int,
    mapping: dict,
    z_profile_extent: tuple[float, float] | list[float] | None = _Z_PROFILE_EXTENT,
    verbose: bool = False,
    overwrite: bool = False,
    map_name: str | None = None,
) -> None:
    """Warp arbor to SAC sheets; save warped view & depth profile.

    *map_name*, the file name of *mapping*, is recorded in the warped skeleton's
    meta (``"map"``) and checked when a cached warp is reused.
    """
    warped_swc = outdir / "skeleton_warped.swc"
    warped_npz = outdir / "skeleton_warped.npz"
    warped_png = outdir / "skeleton_warped.png"
    profile_png = outdir / "strat_profile.png"

    if not overwrite and warped_png.exists() and profile_png.exists():
        if verbose:
            print("Warped arbor and depth profile already exist at:")
            print(f"  {warped_swc}")
            print(f"  {warped_npz}")
            print(f"  {warped_png}")
            print(f"  {profile_png}")
            print("\n")
        expected = {
            "pywarper_version": _dist_version("pywarper"),
            "skeletonized_at": sk.io.load_skeleton_npz(skel_path, mesh=False).meta.get(
                "skeletonized_at"
            ),
        }
        if map_name is not None:
            expected["map"] = map_name
        _stale_note(warped_npz, "--overwrite-profile", expected)
        return

    if verbose:
        print("Warping arbor and building Z-profile …")

    warped = warp_skeleton_fn(
        sk.io.load_skeleton_npz(skel_path),  # μm
        mapping,
        z_profile_extent=z_profile_extent,
        verbose=verbose,
    )
    if map_name is not None:
        warped.meta["map"] = map_name

    with _atomic(warped_swc) as tmp:
        warped.to_swc(tmp)  # μm
    with _atomic(warped_npz) as tmp:
        warped.to_npz(tmp)
    if len(warped.nodes) < 2:
        print(
            f"Note: the skeleton of {seg_id} has a single node; the warped view "
            "and the depth profile are not drawn.\n"
        )
        return
    # 3-D warped view -------------------------------------------------------
    # If a warped mesh exists, plot it together with the warped skeleton
    warped_mesh_path = outdir / "mesh_warped.obj"
    if warped_mesh_path.exists():
        warped_mesh = sk.io.load_mesh(warped_mesh_path)
        fig, _ = sk.plot3v(
            warped,
            warped_mesh,
            scale=(1, 1e-3),
            unit="μm",
            color_by="ntype",
            skel_cmap="Set2",
            title=f"{seg_id} (warped)",
        )
    else:
        fig, _ = sk.plot3v(
            warped,
            scale=1,
            unit="μm",
            color_by="ntype",
            skel_cmap="Set2",
            title=f"{seg_id} (warped)",
        )

    with _atomic(warped_png) as tmp:
        fig.savefig(tmp, dpi=300, bbox_inches="tight")
    plt.close(fig)

    _save_profile_figure(warped, seg_id, profile_png)

    if verbose:
        print("Skeleton warp/profile complete.")
        print("Saved warped skeleton and stratification profile to:")
        print(f"  {warped_swc}")
        print(f"  {warped_npz}")
        print(f"  {warped_png}")
        print(f"  {profile_png}")
        print("\n")


# --- profile figure ------------------------------------------------------------
_FIG_H_IN: Final = 4.0  # fixed physical height  [inch]
_RIGHT_W_IN: Final = 1.25  # physical width of the right pane [inch]
_BASE_FS_PT: Final = 0.030 * _FIG_H_IN * 72  # 3 % of fig-height
_PROFILE_RC: Final = {
    "font.size": _BASE_FS_PT,
    "axes.labelsize": _BASE_FS_PT * 0.8,
    "axes.titlesize": _BASE_FS_PT * 1,
    "xtick.labelsize": _BASE_FS_PT * 0.75,
    "ytick.labelsize": _BASE_FS_PT * 0.75,
    "legend.fontsize": _BASE_FS_PT * 0.75,
}


@mpl.rc_context(_PROFILE_RC)
def _save_profile_figure(warped: sk.Skeleton, seg_id: int, path: Path) -> None:
    """Flattened side view (1 µm on x = 1 µm on z) beside the depth profiles,
    drawn with the figure's own font sizes and saved to *path*."""
    # --------------------------------------------------------------------------- #
    # 1.  Work out how wide the *left* pane must be so that 1 µm on X == 1 µm on Z
    # --------------------------------------------------------------------------- #
    xyz = warped.nodes  # (N, 3) columns → (x, y, z)
    zp = warped.extra["z_profiles"]
    z_lo, z_hi = zp["length"]["extent"]  # the depths shown: the profile's window
    x_span_um = np.ptp(xyz[:, 0])
    LEFT_W_IN = _FIG_H_IN * (x_span_um / (z_hi - z_lo))  # 1:1 scale
    FIG_W_IN = LEFT_W_IN + _RIGHT_W_IN  # total figure width

    # --------------------------------------------------------------------------- #
    # 2.  Make the figure — NO gap between the two cells
    # --------------------------------------------------------------------------- #
    fig, (ax_nodes, ax_prof) = plt.subplots(
        1,
        2,
        figsize=(FIG_W_IN, _FIG_H_IN),
        sharey=True,
        gridspec_kw={"width_ratios": [LEFT_W_IN, _RIGHT_W_IN], "wspace": 0},
    )

    # critical: push the *patch* of each axes against the neighbour
    ax_nodes.set_anchor("E")  # left pane anchored to its *east* side
    ax_prof.set_anchor("W")  # right pane anchored to its *west* side

    # --------------------------------------------------------------------------- #
    # 3.  Left panel — arbor, true 1:1 scale
    # --------------------------------------------------------------------------- #
    sk.plot2d(warped, plane="xz", ax=ax_nodes, color_by="ntype", skel_cmap="Set2")
    ax_nodes.set_xlabel("X (µm)")
    ax_nodes.set_ylabel("Z (µm)")
    ax_nodes.set_aspect("equal", adjustable="box")  # keep the scale

    colors = ["C3", "C0"]
    for i, y in enumerate((0, 12)):
        ax_nodes.axhline(y, ls="--", c=colors[i])
    ax_nodes.text(
        ax_nodes.get_xlim()[1],
        0,
        "ON SAC ",
        va="bottom",
        ha="right",
        fontsize=10,
        color=colors[0],
    )
    ax_nodes.text(
        ax_nodes.get_xlim()[1],
        12,
        "OFF SAC ",
        va="bottom",
        ha="right",
        fontsize=10,
        color=colors[1],
    )
    ax_nodes.spines["top"].set_visible(False)
    ax_nodes.spines["right"].set_visible(False)
    ax_nodes.set_title(f"{seg_id}")
    # --------------------------------------------------------------------------- #
    # 4.  Right panel — fixed-width stratification profile
    # --------------------------------------------------------------------------- #
    ax_prof.plot(
        zp["length"]["distribution"] / zp["length"]["distribution"].sum(),
        zp["length"]["x"],
        lw=2,
        c="black",
        label="path length",
    )
    ax_prof.plot(
        zp["volume"]["distribution"] / zp["volume"]["distribution"].sum(),
        zp["volume"]["x"],
        lw=2,
        c="red",
        label="volume",
    )
    ax_prof.legend(frameon=False)
    ax_prof.set_xlabel("normed density")
    ax_prof.set_title("Z-Profile")

    ax_prof.axhline(0, ls="--", c=colors[0])
    ax_prof.axhline(12, ls="--", c=colors[1])
    ax_prof.spines["top"].set_visible(False)
    ax_prof.spines["right"].set_visible(False)

    for ax in (ax_nodes, ax_prof):
        ax.set_ylim(z_lo, z_hi)

    # --------------------------------------------------------------------------- #
    fig.tight_layout(pad=0, rect=(0.0, 0.0, 1.0, 0.93))

    with _atomic(path) as tmp:
        fig.savefig(tmp, dpi=300, bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)


def warp_mesh_and_save(
    mesh_path: Path,
    outdir: Path,
    mapping: dict,
    seg_id: int,
    verbose: bool,
    overwrite: bool,
) -> None:
    """
    Warp the *raw mesh* and save as OBJ.

    If mesh_warped.obj already exists and overwrite=False, skip re-warping
    and just (re)generate the plot using the existing warped mesh.
    """
    warped_path = outdir / "mesh_warped.obj"
    out_png = outdir / "skeleton_warped.png"

    to_warp = overwrite or not warped_path.exists()

    if verbose:
        if to_warp:
            print("Warping raw mesh (may be slow) …")
        else:
            print("Using existing warped mesh …")

    if to_warp:
        mesh = sk.io.load_mesh(mesh_path)  # nm
        warped = warp_mesh_fn(mesh, mapping, mesh_vertices_scale=1e-3, verbose=verbose)
        warped_mesh = sk.Mesh(warped.vertices, warped.faces)
        with _atomic(warped_path) as tmp:
            sk.io.save_mesh(warped_mesh, tmp)
    else:
        # Load the already-warped mesh from disk
        warped_mesh = sk.io.load_mesh(warped_path)

    # Create the combined plot only if a warped skeleton exists.
    skel_npz_path = outdir / "skeleton_warped.npz"
    if skel_npz_path.exists():
        warped_skel = sk.io.load_skeleton_npz(skel_npz_path)
        fig, _ = sk.plot3v(
            warped_skel,
            warped_mesh,
            scale=(1, 1e-3),
            unit="μm",
            title=f"{seg_id} (warped)",
            color_by="ntype",
            skel_cmap="Set2",
        )
        with _atomic(out_png) as tmp:
            fig.savefig(tmp, dpi=300, bbox_inches="tight")
        plt.close(fig)
    else:
        if verbose:
            print(
                "Warped skeleton not found; skipping combined plot. "
                "(Will be included in warp_skeleton’s plot if available.)"
            )

    if verbose:
        if to_warp and skel_npz_path.exists():
            print("Saved warped mesh and combined plot to:")
            print(f"  {warped_path}")
            print(f"  {out_png}\n")
        elif to_warp and not skel_npz_path.exists():
            print("Saved warped mesh to:")
            print(f"  {warped_path}")
            print("No warped skeleton found; skipped combined plot.\n")
        elif (not to_warp) and skel_npz_path.exists():
            print("Reused warped mesh at:")
            print(f"  {warped_path}")
            print("Saved combined plot to:")
            print(f"  {out_png}\n")
        else:
            print("Reused warped mesh at:")
            print(f"  {warped_path}")
            print("No warped skeleton found; skipped combined plot.\n")


def _gather_all_segids(root_out: Path) -> list[int]:
    """Return sorted list of numeric sub-dir names in *root_out*."""
    return sorted(
        int(p.name) for p in root_out.iterdir() if p.is_dir() and p.name.isdigit()
    )


def run_3dviewer(
    seg_ids: list[int],
    root_out: Path,
    warped: bool,
    *,
    host: str = "127.0.0.1",
    port: int = 8777,
    no_browser: bool = False,
) -> None:
    """
    Load mesh/skeleton pairs for *all* seg_ids and serve them in skeliner's
    browser viewer until interrupted.

    Aborts if any required file is missing.
    """

    if not seg_ids:
        seg_ids = _gather_all_segids(root_out)
        if not seg_ids:
            raise SystemExit(f"No segment folders found in {root_out}")

    meshes: list = []
    skels: list = []
    missing: list = []

    for sid in seg_ids:
        seg_dir = root_out / str(sid)
        mesh_path = seg_dir / ("mesh_warped.obj" if warped else "mesh.obj")
        skel_path = seg_dir / ("skeleton_warped.swc" if warped else "skeleton.swc")

        if not (mesh_path.exists() and skel_path.exists()):
            missing.append((sid, mesh_path, skel_path))
            continue

        meshes.append(sk.io.load_mesh(mesh_path))
        skels.append(sk.io.load_skeleton_swc(skel_path))

    if missing:
        msg = ["Missing files:"]
        for sid, m, s in missing:
            msg.append(
                f"  {sid}: {m if not m.exists() else ''} {s if not s.exists() else ''}"
            )
        msg.append(
            "\nRun `flatone SEG_ID` first (add --warp-mesh if you want warped data)."
        )
        raise SystemExit("\n".join(msg))

    # pass a *pair* of scales → (skeleton_scale, mesh_scale)
    sk.view3d(
        skels,
        meshes,
        scale=(1, 1e-3),
        # one colour per cell; "same" is the viewer's default mesh colour
        mesh_color=mpl.colormaps["tab20"].colors if len(skels) > 1 else "same",
        host=host,
        port=port,
        no_browser=no_browser,
    )


def _dist_version(dist_name: str) -> str:
    """Installed version of a distribution, or 'unknown'."""
    try:
        return version(dist_name)
    except PackageNotFoundError:
        return "unknown"


def _print_versions() -> None:
    """Print key package versions at startup."""
    pkgs = [
        ("flatone", __version__),
        ("caveclient", _dist_version("caveclient")),
        ("cloudvolume", _dist_version("cloud-volume")),
        ("pcg_skel", _dist_version("pcg-skel")),
        ("skeliner", _dist_version("skeliner")),
        ("pywarper", _dist_version("pywarper")),
    ]
    w = max(len(name) for name, _ in pkgs)
    print("Package versions:")
    for name, ver in pkgs:
        print(f"  {name:<{w}}  {ver}")
    print()


# ---------- CLI entry-point ---------------------------------------------- #


# ──────────────────────────────────────────────────────────────────────
# CLI helpers
# ──────────────────────────────────────────────────────────────────────
_SOMA_DEFAULTS: Final = {
    "soma_threshold": 99.9,
    "soma_distance_factor": 4.0,
    "soma_init_guess": ("z", "min"),
}


def _build_pipeline_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="flatone",
        description="Flatten one Eyewire-II neuron automatically.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )

    # mandatory segment ID
    p.add_argument("seg_id", type=int, help="EM segment ID")

    # I/O
    p.add_argument(
        "--output-dir",
        type=Path,
        default=Path("./output"),
        help="directory for meshes, skeletons, and plots",
    )

    # overwrite flags
    g = p.add_argument_group("overwrite")
    g.add_argument("--overwrite", action="store_true")
    g.add_argument("--overwrite-mesh", action="store_true")
    g.add_argument("--overwrite-skeleton", action="store_true")
    g.add_argument("--overwrite-profile", action="store_true")
    g.add_argument("--overwrite-warped-mesh", action="store_true")
    g.add_argument("--overwrite-cave-skeleton", action="store_true")

    # other options
    p.add_argument("--no-verbose", dest="verbose", action="store_false")
    p.add_argument(
        "--z-profile-extent",
        type=float,
        nargs=2,
        default=list(_Z_PROFILE_EXTENT),
        metavar=("Z_MIN", "Z_MAX"),
    )
    p.add_argument(
        "-m",
        "--mapping",
        default="j2",
        help="mapping: 'j1', 'j2' (default) or path to .npz",
    )
    p.add_argument("--warp-mesh", action="store_true", help="also warp the raw mesh")

    p.add_argument(
        "-v", "--version", action="version", version=__version__, help="show version"
    )

    p.add_argument(
        "--direct",
        action="store_true",
        help=(
            "skeletonize the raw mesh directly, without skeliner's mesh "
            "preprocessing: faster, less accurate. The --soma-threshold, "
            "--soma-distance-factor and --soma-init-guess options tune this "
            "route only."
        ),
    )
    p.add_argument(
        "--soma-threshold",
        type=float,
        help=(
            "Percentile (0-100) of the node radius distribution used to detect the "
            "soma; default: 99.9. Only with --direct."
        ),
    )
    p.add_argument(
        "--soma-distance-factor",
        type=float,
        help=(
            "Distance factor for soma detection: keeps candidate nodes within "
            "factor × R_max of the largest-radius node; higher values admit more "
            "distant candidates (default: 4). Only with --direct."
        ),
    )
    p.add_argument(
        "--soma-init-guess",
        nargs=2,
        metavar=("AXIS", "EXTREME"),
        help=(
            "Initial guess for soma seeding: provide axis and extreme, e.g. "
            "'z min' (default). AXIS ∈ {x,y,z}; EXTREME ∈ {min,max}. "
            "Only with --direct."
        ),
    )
    p.add_argument(
        "--soma-pos",
        type=int,
        nargs=3,
        metavar=("X", "Y", "Z"),
        default=None,
        help=(
            "Soma position in voxel coordinates: the preprocessing looks for the "
            "soma there, and the CAVE skeleton is rooted there (root-point "
            "anchoring and soma collapse)"
        ),
    )
    p.add_argument(
        "--root-point-resolution",
        type=int,
        nargs=3,
        metavar=("X", "Y", "Z"),
        default=[16, 16, 40],
        help="Resolution in nm/voxel for the soma position (default: 16 16 40)",
    )

    return p


def _build_viewer_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="flatone view3d",
        description=(
            "Interactive 3-D viewer: serves the cells on a local web page and\n"
            "opens it in the browser; runs until interrupted (Ctrl-C)."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )

    p.add_argument(
        "seg_ids",
        type=int,
        nargs="*",
        metavar="SEG_ID",
        help="zero or more segment IDs (omit to load every folder under --output-dir)",
    )
    p.add_argument(
        "--output-dir",
        type=Path,
        default=Path("./output"),
        help="root directory containing segment sub-folders",
    )
    p.add_argument(
        "--warped", action="store_true", help="show warped mesh + warped skeleton"
    )
    p.add_argument("--port", type=int, default=8777, help="server port (8777)")
    p.add_argument("--host", default="127.0.0.1", help="server host (127.0.0.1)")
    p.add_argument(
        "--no-browser",
        action="store_true",
        help="don't open the browser; open the printed URL yourself",
    )
    return p


def _build_get_mesh_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="flatone get-mesh",
        description="Download the mesh for a segment",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument("seg_id", type=int, help="EM segment ID")
    p.add_argument(
        "--output-dir",
        type=Path,
        default=Path("./output"),
        help="directory for meshes, skeletons, and plots",
    )
    p.add_argument("--overwrite", action="store_true")
    p.add_argument("--no-verbose", dest="verbose", action="store_false")
    return p


def _build_get_cave_skeleton_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="flatone get-cave-skeleton",
        description="Download the CAVE skeleton for a segment",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument("seg_id", type=int, help="EM segment ID")
    p.add_argument(
        "--output-dir",
        type=Path,
        default=Path("./output"),
        help="directory for meshes, skeletons, and plots",
    )
    p.add_argument(
        "--soma-pos",
        type=int,
        nargs=3,
        metavar=("X", "Y", "Z"),
        default=None,
        help=(
            "Soma position in voxel coordinates; enables root-point anchoring "
            "and soma collapse"
        ),
    )
    p.add_argument(
        "--root-point-resolution",
        type=int,
        nargs=3,
        metavar=("X", "Y", "Z"),
        default=[16, 16, 40],
        help="Resolution in nm/voxel for the soma position (default: 16 16 40)",
    )
    p.add_argument("--overwrite", action="store_true")
    p.add_argument("--no-verbose", dest="verbose", action="store_false")
    return p


def _print_top_help() -> None:
    """Combined help when user calls just `flatone -h`."""
    _build_pipeline_parser().print_help()
    print(
        "\nSUB-COMMANDS\n"
        "  view3d              interactive 3-D viewer (in the browser)\n"
        "  get-mesh            download the mesh only\n"
        "  get-cave-skeleton   download the CAVE skeleton only\n"
        "  add-token           store a CAVEclient token\n"
        "\nRun  “flatone <sub-command> -h”  for details.\n"
    )
    sys.exit(0)


# ──────────────────────────────────────────────────────────────────────
# Main entry-point
# ──────────────────────────────────────────────────────────────────────
def main() -> None:
    mpl.use("Agg", force=True)  # figures are only ever written to files
    argv = sys.argv[1:]

    # handle --version / -v
    if "-v" in argv or "--version" in argv:
        print(__version__)
        return

    # top-level help
    if not argv or argv[0] in ("-h", "--help"):
        _print_top_help()

    # add caveclient token
    if argv[0] == "add-token":
        args = _build_token_parser().parse_args(argv[1:])
        from caveclient import CAVEclient

        CAVEclient().auth.save_token(token=args.token)
        print("Token saved. You can now try running `flatone SEG_ID` again.")
        return

    # skeliner's browser viewer
    if argv[0] == "view3d":
        args = _build_viewer_parser().parse_args(argv[1:])
        run_3dviewer(
            args.seg_ids,
            args.output_dir,
            warped=args.warped,
            host=args.host,
            port=args.port,
            no_browser=args.no_browser,
        )
        return

    # download mesh only
    if argv[0] == "get-mesh":
        args = _build_get_mesh_parser().parse_args(argv[1:])
        outdir = args.output_dir / str(args.seg_id)
        outdir.mkdir(parents=True, exist_ok=True)
        fetch_mesh(args.seg_id, outdir, args.verbose, args.overwrite)
        return

    # download CAVE skeleton only
    if argv[0] == "get-cave-skeleton":
        args = _build_get_cave_skeleton_parser().parse_args(argv[1:])
        outdir = args.output_dir / str(args.seg_id)
        outdir.mkdir(parents=True, exist_ok=True)
        fetch_cave_skeleton(
            args.seg_id,
            outdir,
            args.verbose,
            args.overwrite,
            soma_pos=args.soma_pos,
            root_point_resolution=args.root_point_resolution,
        )
        return

    # otherwise: pipeline
    args = _build_pipeline_parser().parse_args(argv)

    if args.verbose:
        _print_versions()

    given = [k for k in _SOMA_DEFAULTS if getattr(args, k) is not None]
    if given and not args.direct:
        options = ", ".join("--" + k.replace("_", "-") for k in given)
        print(f"Note: ignoring {options} (used with --direct only).\n")
    for k, default in _SOMA_DEFAULTS.items():
        if getattr(args, k) is None:
            setattr(args, k, default)

    soma_point = None
    if args.soma_pos is not None:
        soma_point = [
            p * r
            for p, r in zip(args.soma_pos, args.root_point_resolution, strict=True)
        ]  # nm

    outdir = args.output_dir / str(args.seg_id)
    outdir.mkdir(parents=True, exist_ok=True)

    ow_mesh = args.overwrite or args.overwrite_mesh
    ow_skel = args.overwrite or args.overwrite_skeleton
    ow_prof = args.overwrite or args.overwrite_profile
    ow_meshwarp = args.overwrite or args.overwrite_warped_mesh
    ow_cave_skel = args.overwrite or args.overwrite_cave_skeleton

    mesh_path = fetch_mesh(args.seg_id, outdir, args.verbose, ow_mesh)
    fetch_cave_skeleton(
        args.seg_id,
        outdir,
        args.verbose,
        ow_cave_skel,
        soma_pos=args.soma_pos,
        root_point_resolution=args.root_point_resolution,
    )
    skel_path = build_skeleton(
        mesh_path,
        outdir,
        args.seg_id,
        direct=args.direct,
        soma_point=soma_point,
        soma_threshold=args.soma_threshold,
        soma_distance_factor=args.soma_distance_factor,
        soma_init_guess_axis=args.soma_init_guess[0],
        soma_init_guess_mode=args.soma_init_guess[1],
        verbose=args.verbose,
        overwrite=ow_skel,
    )
    map_path = _resolve_mapping_file(args.mapping)
    mapping = _load_global_mapping(map_path, verbose=args.verbose)

    # Optionally warp the mesh first so that warp_skeleton can overlay it
    if args.warp_mesh:
        warp_mesh_and_save(
            mesh_path, outdir, mapping, args.seg_id, args.verbose, ow_meshwarp
        )

    warp_skeleton(
        skel_path,
        outdir,
        args.seg_id,
        mapping,
        z_profile_extent=args.z_profile_extent,
        verbose=args.verbose,
        overwrite=ow_prof,
        map_name=map_path.name,
    )


if __name__ == "__main__":
    main()
