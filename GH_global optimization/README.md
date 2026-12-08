# Free-form Surface Approximation Using Rotational Patches

Fit surfaces of revolution to a layout of four-sided mesh patches, optimize neighboring patches together, and tessellate the result into panels. The Grasshopper definition shows the input, initial fit, optimized patches, and colored panels.

## Run the example

1. Place the five DLLs listed below in the `lib/` folder beside `RotationalPatches.gh`. Keep that folder with the definition when you move it.
2. Open [RotPatch_Global optimization.gh](RotPatch_Global optimization.gh) in Grasshopper. 
3. In Rhino, see the visualization of the models. In Grasshopper, read the **Counts and approximation errors**.


### Dependencies

The [third-party notices](THIRD_PARTY_NOTICES.md) identify the licenses for the tested versions. Both fitting scripts call the GPL-licensed edition of ALGLIB. See the distribution note before redistributing the combined application.

| Dependency | Version used | Purpose |
| --- | --- | --- |
| [Human](https://www.food4rhino.com/en/app/human) | Grasshopper assembly 1.7.3 | Viewport curve widths and materials |
| [AutoDiff](https://www.nuget.org/packages/AutoDiff/1.2.2) | 1.2.2 | Objective derivatives |
| [ALGLIB 4.0 C# archive](https://www.alglib.net/translator/re/alglib-4.00.0.csharp.gpl.zip) | 4.0, `alglib400gpl_net2.dll` | Numerical optimization |
| [Plankton](https://github.com/meshmash/Plankton/releases/tag/v0.4.2) | 0.4.2, `Plankton.dll` and `PlanktonGh.dll` | Mesh topology and Rhino mesh conversion |
| [Math.NET Numerics](https://www.nuget.org/packages/MathNet.Numerics/5.0.0-alpha02) | 5.0.0-alpha02 (net48) | Sparse linear algebra for smoothing |

The scripts reference `lib/AutoDiff.dll`, `lib/alglib400gpl_net2.dll`, `lib/MathNet.Numerics.dll`, `lib/Plankton.dll`, and `lib/PlanktonGh.dll`. In the ALGLIB download, the tested DLL is under `alglib-csharp/lib-csharp-core/`. The DLLs in `lib/` are excluded from Git. If your Plankton distribution provides its Grasshopper assembly as `Plankton.gha`, the local build option below accepts that filename.

## Use another layout

Right-click **Input patch meshes** and choose **Set Multiple Meshes**, or connect your mesh list there. Supply one connected, four-sided mesh region per patch in a single list. The first patch anchors the layout. **Target span** sets the longest dimension of the combined world bounding box. Distances such as **Panel length** use these normalized model units.

| Canvas control | What it changes |
| --- | --- |
| Sample density / Profile control points | Sampling resolution and the number of B-spline profile controls |
| Merge threshold / Max. merges | Which adjacent patches can merge and the maximum number of merge steps. Use zero steps to retain the input partition. |
| Closeness / Boundary closeness / Gap closure | Fit to the target, attraction to the target boundary, and closure between neighboring fitted patches |
| Tangent continuity / Normal continuity / Profile fairness / Coplanarity | Relative weights in joint patch optimization |
| Symmetry plane / Symmetry | Plane and weight for the optional symmetry term. The example uses World XY and weight zero. |
| Panel length / Smooth mesh / Smoothing iterations | Target panel size, smoothing toggle, and number of additional smooth–optimize passes |
| Stage spacing / Panel display offset | Translation of the viewport copies. The fitting and optimization components expose geometry in the common calculation frame. |

## Outputs

**Fit rotational patches** exposes the fitted surfaces (`oBreps`), their first edge curves (`oArcs`), and the merged patch meshes (`Test`). **Optimize and panelize** exposes the optimized surfaces and arcs, the panel surfaces (`oTessellation`), the assembled mesh before and after smoothing (`oCompleteMesh`, `oSmoothedMesh`), and one class ID per mesh face (`oMeshColors`). An ID of `-1` marks a gray face. `oCheck` gives the individual objective terms.

| Saved example | Value |
| --- | ---: |
| Input patches / fitted patches | 12 / 12 |
| Total faces | 1,704 |
| Distinct panel colors, as reported | 109 |
| Gray faces | 811 |
| Color classes / faces | 0.063967 |
| Repetition ratio | 0.460094 |

The report retains the original counting convention. It subtracts one reserved class from the number of distinct face IDs. With `k` reported color classes, `g` gray faces and `n` total faces, the displayed repetition ratio is `1 − (k + g) / n`.

## C# source

Each file mirrors a complete embedded Grasshopper script. The main entry points are [FitRotationalPatches.cs](src/FitRotationalPatches.cs) for patch merging and initial fitting, and [GlobalOptimization.cs](src/GlobalOptimization.cs) for joint optimization, tessellation, and smoothing. 

## Paper

Yuanpeng Liu, Yi Min Xie, Ting-Uei Lee, Ziqi Wang, and Nico Pietroni. 2025. *Free-form Surface Approximation Using Rotational Patches*. ACM Transactions on Graphics 44(5), Article 168. [Publisher’s version](https://doi.org/10.1145/3744707)
