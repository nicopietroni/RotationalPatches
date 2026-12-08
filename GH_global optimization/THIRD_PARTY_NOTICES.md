# Third-party notices

Rotational Patches uses the following software. Users install the listed libraries and plug-ins separately. The source release contains the Grasshopper definition and the project's C# scripts. Each dependency retains its upstream license.

| Dependency used in the example | License or terms | Upstream notice |
| --- | --- | --- |
| ALGLIB 4.00.0 for C#, `alglib400gpl_net2.dll` | GNU General Public License, version 2 or later (`GPL-2.0-or-later`). Credited to Sergey Bochkanov and the ALGLIB contributors. | [Tested source and binary distribution](https://www.alglib.net/translator/re/alglib-4.00.0.csharp.gpl.zip) · [Publisher’s licensing FAQ](https://www.alglib.net/faq.php) |
| Plankton 0.4.2, `Plankton.dll` and the PlanktonGh assembly | GNU Lesser General Public License, version 3 or later (`LGPL-3.0-or-later`). Copyright © 2013 Daniel Piker and Will Pearson. | [License declaration for v0.4.2](https://github.com/meshmash/Plankton/blob/v0.4.2/README.md#license) |
| AutoDiff 1.2.2 | MIT. Copyright © 2018 Alex Shtof. | [License linked by the package](https://github.com/alexshtf/autodiff/blob/f7999d23ee903d152a56164aec81389395f244df/license.md) |
| Math.NET Numerics 5.0.0-alpha02 (net48) | MIT. Copyright © 2002–2021 Math.NET. | [License for v5.0.0-alpha02](https://github.com/mathnet/mathnet-numerics/blob/v5.0.0-alpha02/LICENSE.md) |
| Human for Grasshopper, package 1.3.1, assembly 1.7.3 | Copyright © 2020 Andrew Heumann. The installed package contains no license file. Obtain the plug-in from the author and confirm redistribution terms with the author before bundling it. | [Human project page](https://www.food4rhino.com/en/app/human) · [Licensing discussion](https://discourse.mcneel.com/t/human-license-type/189843) |
| Rhino 9 and Grasshopper, including RhinoCommon and the Grasshopper API | The installed Rhino application is subject to McNeel’s EULA. McNeel publishes an MIT license for its developer SDKs and APIs, including RhinoCommon and the Grasshopper API. The rebuild tool uses GH_IO from the installed host. | [Rhino 9 EULA](https://www.rhino3d.com/9/eula/) · [McNeel developer license](https://developer.rhino3d.com/en/license/) |

The tested ALGLIB and Math.NET DLLs match the corresponding upstream binaries byte for byte. The locally tested AutoDiff DLL reports version 1.2.2 and differs from the published net46 binary. The MIT entry identifies the upstream AutoDiff package. The GitHub release omits the local DLL.

## Distribution

Both fitting scripts load and call ALGLIB inside Rhino. When distributing a combined work covered by the GPL, the GPL’s licensing and corresponding-source requirements apply. Asking users to download the DLL separately leaves the licensing of that combination to be assessed. Anyone redistributing a combined application should review ALGLIB’s terms together with the terms for the Rhino host. [ALGLIB FAQ](https://www.alglib.net/faq.php) · [GNU guidance on GPL libraries](https://www.gnu.org/licenses/gpl-faq.html#IfLibraryIsGPL)

If redistributing copies of the MIT libraries, include their full copyright and permission notices. If redistributing Plankton, follow its LGPL terms, including the applicable license, source, and library-replacement provisions. The links above identify the notices for the versions used here.

This file documents third-party software. The choice of license for the original Rotational Patches code belongs to its rights holders.
