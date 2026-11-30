# flatone

> __IMPORTANT__ 
>
> After v0.1.16, `flatone` will be under maintainance mode, which means it will likely not receive more updates before we figure out how to proceed with it. Please use our web-based alternative [Morpho-Typer](https://codex-mouse.pniapps.org/ew2/morpho_typer) primarily in the meantime. 

`flatone` is a command-line tool that automatically (1) downloads the mesh of an EyeWire II neuron as `.obj` with [CaveClient/CloudVolume](https://github.com/seung-lab/cloud-volume), (2) downloads the CAVE skeleton as `.swc` with [pcg_skel](https://github.com/AllenInstitute/pcg_skel), (3) skeletonizes the mesh as an `.swc` with [skeliner](https://github.com/berenslab/skeliner) and (4) flattens it with [pywarper](https://github.com/berenslab/pywarper).

> __NOTE__ 
>
> 1. `flatone` is designed for quick, exploratory inspection. Skeletons and warps are generated with the default parameters of `skeliner` and `pywarper`, most of them cannot be tuned directly in `flatone`, so results might not be optimal for some cells. For higher-precision results, run `skeliner` and `pywarper` directly and fine-tune the parameters.
>
> 2. `flatone` v0.1.16 should now run on native Windows (but untested).
>
> 3. As of 2025-10-16 this repository stores cached assets with Git LFS. If you cloned the repo before that date, bring your checkout back in sync once with:
> ```
> git fetch origin
> git switch main
> git reset --hard origin/main
> git lfs install
> git lfs pull
> ```

## Installation
```bash
# prerequisites
## mac
brew update
brew install git-lfs

## debian/ubuntu/WSL 
sudo apt-get update
sudo apt-get install git-lfs

# clone this repo 
git lfs install
git clone git@github.com:berenslab/flatone.git
cd flatone 
git lfs pull

# it's highly recommended to install it with uv
uv sync

# now you can check if it works
uv run flatone -v

 # or you can run it within the .venv
source .venv/bin/activate
flatone -v
```

## Updating

The global map files shipped with `flatone` are currently draft versions (`20251016`), which correspond to the version used for the resource paper manuscript. After the preprint is out, these will be updated with the latest list of proofread SACs. To get the latest maps:

```bash
cd flatone
git pull
git lfs pull
uv sync
```

## Usage

All you need to do is provide the segment ID of an EW2 neuron you'd like to preview: 

```bash
flatone SEGMENT_ID
```

If you don't have a CAVEClient token stored in the system yet, `flatone` will call `CAVEclient().auth.get_new_token()` internally,  and prints something like:

```
No CAVEclient token found.

New Tokens need to be acquired by hand. Please follow the following steps:
    1) Go to: https://<URL>
    2) Log in with your Google account and copy the token shown.
    3) Add it to Flatone with:
    flatone add-token <TOKEN>
    Note: ...
    Warning! ...
```

Just follow the link, copy the token, and register it with:

```bash
flatone add-token <TOKEN>
```

The token is stored in `~/.cloudvolume/secrets`. Now you can rerun the command:

```bash
flatone SEGMENT_ID
```

This will create an `output` directory in the same directory:

```bash
output
└── 7205759405XXXXXXXX
    ├── mesh_warped.obj    # only if `--warp-mesh` is explicitly set
    ├── mesh.obj
    ├── skeleton-cave.swc  # CAVE skeleton via pcg_skel
    ├── skeleton_warped.npz
    ├── skeleton_warped.png
    ├── skeleton_warped.swc
    ├── skeleton.npz
    ├── skeleton.png
    ├── skeleton.swc
    └── strat_profile.png
```

`flatone` currently supports a handful (but very limited) of customization:

- `--overwrite-*` flags redo individual steps;
- switch the conformal map with `--mapping j1` (default `j2`: much faster, but slightly less accurate);
- change the z-extends for the stratification profile, e.g.: `flatone SEG_ID --overwrite-profile --z-profile-extent -30 50`
- change the soma detection threshold if the default failed, e.g.: `flatone SEG_ID --soma-threshold 90 --overwrite-skeleton --overwrite-profile`
- change the initial soma guess (needed if there's no soma in the mesh), e.g.: `flatone SEG_ID --soma-init-guess z max --overwrite-skeleton --overwrite-profile`
- provide a soma position for the CAVE skeleton (enables root-point anchoring and soma collapse): `flatone SEG_ID --soma-pos X Y Z` (voxel coordinates, default resolution `16 16 40` nm/voxel, adjustable with `--root-point-resolution`)

You can also warp the mesh, but it's not in the default as it's a much slower process and not always needed to do. You can run `flatone SEGMENT_ID --warp-mesh` to warp the mesh (and the previous steps will not be recomputed unless you also provide any of the `--overwrite*` flags).

### Standalone data downloads

You can download individual data products without running the full pipeline:

```bash
# download just the mesh
flatone get-mesh SEGMENT_ID

# download just the CAVE skeleton
flatone get-cave-skeleton SEGMENT_ID

# with soma position for root-point anchoring
flatone get-cave-skeleton SEGMENT_ID --soma-pos X Y Z
```

### Interactive viewer

`flatone` also has a (limited) interactive 3d viewer, which you can activate via `flatone view3d`. You can append a SEGMENT_ID after it to just view this cell, or without it, to view all cells within the `output/` folder. By default, it will view the unwarped meshes and skeletons together, if you warped the mesh already, you can also view the warped meshes and skeletons with `flatone view3d --warped`. You can also curate a different set of cells in another folder, then view them with `flatone view3d --warped --output-dir="path/to/another/folder".

Check `flatone -h` for more details.
