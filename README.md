# Free-form Surface Approximation Using Rotational Patches

Code of the paper:

> Yuanpeng Liu, Yi Min Xie, Ting-Uei Lee, Ziqi Wang, Nico Pietroni.
> **Free-form Surface Approximation Using Rotational Patches.**
> *ACM Transactions on Graphics* 44(5), 168:1–168:14, 2025.
> [DOI 10.1145/3744707](https://doi.org/10.1145/3744707)

![teaser](images/teaser.jpg)

Starting from a triangle mesh, the method decomposes the surface into
patches that can each be approximated by a rotational patch: a surface
obtained by rotating a B-spline profile curve around an axis by an arc. Every
patch of the layout is split into quads by its dual, each quad is fitted by a
rotational patch, and a patch is accepted when the fit stays within the
maximum error from the surface.

> **Note.** This is an improved version of the code used for the paper (ported
> to the current TracingFieldLib, with bug fixes, faster fitting, merged dual
> splits and an optional symmetric decomposition). The results can therefore
> differ from the ones shown in the paper.

```bibtex
@article{10.1145/3744707,
  author    = {Liu, Yuanpeng and Xie, Yi Min and Lee, Ting-Uei and Wang, Ziqi and Pietroni, Nico},
  title     = {Free-form Surface Approximation Using Rotational Patches},
  journal   = {ACM Transactions on Graphics},
  publisher = {Association for Computing Machinery},
  address   = {New York, NY, USA},
  volume    = {44},
  number    = {5},
  articleno = {168},
  pages     = {168:1--168:14},
  year      = {2025},
  doi       = {10.1145/3744707}
}
```

## Repository

| Folder / file | What it is |
|---|---|
| `main.cpp` | the application: interface, batch pipeline, save |
| `rotational_patch_include/rotosymmetry_decomposition_conditions.h` | the decomposition condition: dual of the patches (merged splits), rotational fit, error check |
| `rotational_patch_include/rotosymmetry_error.h` | fit of a quad patch with a rotational patch (axis initialization, L-BFGS optimization) |
| `rotational_patch_include/core/` | B-spline curves and the fitting of the profile curve |
| `rotational_patch_include/GL_rotosymmetry.h` | drawing of the dual and rotational patches |
| `rotational_patch_include/libs/` | [ALGLIB](https://www.alglib.net) (optimization) and [FADBAD++](http://www.fadbad.com) (automatic differentiation) |
| `images/` | images of this README (`teaser.jpg`) |

## Build

Dependencies:

- [TracingFieldLib](https://github.com/nicopietroni) (header only; with the
  dual split options in `field_graph/dual_patches.h`), with its
  `external_lib` (Eigen, libigl);
- [Dear ImGui](https://github.com/ocornut/imgui) sources;
- GLFW and GLEW installed (macOS: `brew install glfw glew`);
- a C++17 compiler and CMake ≥ 3.16.

ALGLIB and FADBAD++ are included in `rotational_patch_include/libs`.

Expected folder layout (the paths are relative):

```
00_GeoProjects/
├── TracingFieldLib/
│   ├── include/
│   └── external_lib/ (eigen-3.4.0, libigl)
└── rot_symm_deco/            <- this repository
```

The ImGui folder is set by `IMGUI_DIR` at the top of `CMakeLists.txt`.

```
mkdir build && cd build
cmake ..
make -j
```

Release (`-O3`) by default: in Debug the fit of the rotational patches is
much slower.

## Usage

```
./rot_symm_deco mesh.obj [mesh.ffield] [batch] [-rot_err e] [-numsampl n] [-numcontrol n] [-only_non_quad] [-symmetry] [-local_dual] [-verbose] [-dual_split mode]
```

- `mesh.obj`: the input triangle mesh;
- `mesh.ffield` / `mesh.field`: optional cross field (e.g. one computed
  elsewhere); without it the field is computed from the curvature;
- `batch`: runs the *BATCH PROCESS*, saves everything (as *SAVE ALL*) and
  exits, without the interface;
- `-rot_err e`: maximum error of the rotational fit, fraction of the bounding
  box diagonal (default 0.1);
- `-numsampl n`: samples per direction used by the fit (default 6);
- `-numcontrol n`: control points of the B-spline profile curve (default 6);
- `-only_non_quad`: the quad patches are fitted as they are, only the other
  ones are split by their dual;
- `-symmetry`: symmetric decomposition (plane x = 0);
- `-local_dual`: the dual of each patch computed alone (the split edges of
  two neighboring patches are not merged);
- `-verbose`: the prints of each fit;
- `-dual_split mode`: how the dual splits the patches (`middle`, `angle`,
  `equal`, `quad`, `pita`, `cc`; default `middle`).

### Pipeline (*BATCH PROCESS*)

1. with symmetry: the mesh is cut on the plane x = 0 and only the positive
   half is processed (the field is computed on the half);
2. cross field (unless already computed with *Process Field*): from the
   curvature (*Ring*) if chosen or if there is none, then, if chosen,
   smoothed with the global polyvector smoothing (*Smoothness*);
3. the faces around close singularities are refined (*Sing Dist*);
4. tracing graph (*Drift*, *Max Angle*, *Diffuse Step*), patches and
   conditions;
5. decomposition (`PatchDecomposer::BatchDecompose`): paths are added where
   the patches are not solved, then the unnecessary ones are removed. A patch
   is solved when it has one boundary, is disk-like and the rotational
   patches fitted to the quads of its dual are within the maximum error;
6. the rotational patches of the final layout are fitted again.

With *Relax Paths* (default) the decomposition ends with an optimization of
the paths (they are moved to spread them, keeping the conditions, then the
ones not needed anymore are removed). With *Dynamic Smooth* (default) the
mesh is smoothed around each added or moved path, and with *Final Smooth*
(default) all the paths are smoothed at the end, before the last fit of the
rotational patches.

**Dual.** Every patch is split into quads by its dual: one vertex inside
the patch, one split edge on each side. *Dual Split* (`-dual_split`) chooses
how: *Middle* (default, `middle`: the split edges at the middle of the sides
by length, the central vertex that makes the angles of the quads closest
to the ideal ones), *Angle* (`angle`), *Equal Side* (`equal`),
*Quadrangulation* (`quad`), *Pitagora* (`pita`) (split edges and central
vertex optimized together for that quality of the quads, starting from the
middle), *CC-ability* (`cc`: the split edges from the Catmull-Clark ratios,
the default of the library). The singularities of the field are never kept
fixed as central vertices. With *Merge Dual Splits* (default)
the dual is computed on all the patches together and the split edge of a
side shared by two patches is the same for both (`SnapSides` of the dual),
so that no T-junction comes from the splits; the patches are checked on
it.
The remaining T-junctions come from the T-junctions of the patch layout.

### Interface

**Tools**

- results of the last decomposition (patches, rotational patches, patches
  within the maximum error, error of the fit);
- *BATCH PROCESS*, *Symmetry*, *Save All* (save everything after the Batch
  Process, as the command line batch);
- *Field*: *Init By Curvature* (off by default when a field is passed,
  always on otherwise; *Advanced*: *Ring*), *Smooth Field* (on by default;
  *Advanced*: *Smoothness*);
- *Patch Structure*: *Split Only Non-Quad*; *Relax Paths* (on by default:
  at the end the paths are moved to spread them, then the ones not needed
  are removed; slower, every move fits the patches again); *Split When
  Remove* (off by default); *Dynamic Smooth* (on by default: the mesh is
  smoothed around each added or relaxed path) with its *Steps*; *Final
  Smooth* (on by default: at the end all the paths are smoothed, then the
  rotational patches are fitted) with its *Passes* (default 2);
- *Advanced Graph*: *Min Sing Distance* (minimum distance between two
  singularities, in edges: the faces around closer singularities are
  refined), *Initial Sample* (candidate paths, default 6000), *Drift*, *Max
  Angle*, *Diffuse Step*;
- *Step by step* (closed by default): *Process Field* (the field alone, to
  see it; the Batch Process then uses it), *Init Tracing* (close
  singularities refined, graph, patches and candidate paths), path sampling
  options (*Dynamic Update*, *Only Where Needed*, *Stop When Solved*), *Add
  Next*, *Remove*, *Split*, *Reupdate All*;
- *Save* (closed by default): *SAVE ALL* and the single files.

**Conditions** (one boundary and disk-like: always on)

- *Rotational Patch*: *Use*, *RotoSymm Error* (fraction of the diagonal).
  *Advanced*: *Num Samples*, *Num ControlP*, *Verbose* (the prints of each
  fit), *Dual Split* (how the dual splits the patches, see below), *Merge
  Dual Splits*.
- *Sides*: *Min Sides* (0 to 3, default 3), *Max Sides* (5 or 6, default 5;
  also the largest patch that gets a rotational dual).
- *Singularities*: *Single Singularity*, *Match Singularities* (off by
  default).

The console shows one line per solve of the rotational patches (`[RotFit]`:
patches, rotational ones, the ones within the error, pieces fitted or taken
from the cache, largest error as a fraction of the threshold, time).

**Render**

- *Draw Target Mesh* (with the paths of the layout), *Draw Rotational
  Patches*; with *Symmetry*: *Draw Symmetry Plane*, *Draw Mirror*;
- *Color*: *Uniform*, *By Patch* (a patch and its rotational patches with
  the same color), *Error* (the target mesh by the distance of its vertices
  from the rotational patches, the rotational patches by the distance of
  their vertices from the input mesh; blue 0, red at the threshold). Note
  that the threshold of the condition is on the RMS distance of each quad,
  so single vertices can be red;
- *Advanced*: *Draw Field*, *Draw Singularities*, *Draw Dual*, *Draw Patch*
  (one rotational patch only).

### Output

*SAVE ALL* (in the *Save* section of *Tools*, or *Save All* next to
*Symmetry* to save after each Batch Process) and the command line `batch`
write in the folder `<mesh>_D<error>[_Q][_Curv][_Sym]` next to the input
(`_Q`: quads split too, `_Curv`: field from the curvature, `_Sym`:
symmetry):

| File | Content |
|---|---|
| `<mesh>_setup.txt` | command line, all the options, time and statistics |
| `<mesh><i>_dual.obj` | each quad of the dual (with symmetry mirrored, a quad on the plane joined to its mirror) |
| `<mesh><i>_rot.obj` | the rotational patches of each patch (with symmetry with their mirror) |
| `<mesh>_layout.obj` | the target mesh of the layout (with symmetry the whole mirrored mesh) |
| `<mesh>_layout.ffield`, `.patch`, `<mesh>_submesh.obj` | field, patch layout and patches as separate pieces (with symmetry `_half`, of the half, and `<mesh>_layout_half.obj`) |

The single buttons of the *Save* section (*Dual Submesh*, *SubMeshes*,
*Patches*, *Field*, *Mesh*) write next to the input.

## License

Non-commercial license, see [LICENSE](LICENSE). For commercial licensing
contact Yuanpeng Liu (yuanpeng.l@outlook.com) or Nico Pietroni
(nico.pietroni@gmail.com).

ALGLIB and FADBAD++ in `rotational_patch_include/libs` keep their own
licenses (see their folders).
