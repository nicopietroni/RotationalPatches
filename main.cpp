#include <GL/glew.h>
#include "imgui.h"
#include "imgui_impl_glfw.h"
#include "imgui_impl_opengl2.h"
#include <iostream>
#include <stdio.h>
#include <UI/orbitball.h>

#ifdef __APPLE__
#define GL_SILENCE_DEPRECATION
#endif

#include <GLFW/glfw3.h>
#include <filesystem>
#include <iomanip>
#include "IO/io_obj.h"
#include "IO/file_path_functions.h"
#include <point3.h>
#include <box3.h>
#include <GL_functions/GLDrawMesh.h>
#include <GL_functions/GLDrawField.h>
#include <GL_functions/GLDrawGraph.h>
#include <GL_functions/GLDrawPatchData.h>

#include "IO/io_field.h"
#include <connectivity.h>
#include <field_graph/graph.h>
#include <field_graph/initialize_graph.h>
#include <field_graph/graph_tracing.h>
#include <field_graph/path_functions.h>
#include <chrono>
#include <field_graph/tracing_interface.h>
#include <field_graph/path_sampling.h>
#include "tangent_space_smooth.h"
#include <field_graph/patch_managing.h>
#include <field_graph/patch_decomposer.h>
#include <field_graph/refine_for_tracing.h>
#include <mesh_functions.h>
#include <field_graph/dual_patches.h>
#include <field_graph/UV_decomposition_conditions.h>
#include <cross_field_functions.h>
#include <smooth_cross_field.h>

// #include "rotosymmetry_decomposition_conditions.h"
// #include "cubic_b_spline.h"
// #include "spline_curve_fitting.h"
#include "rotational_patch_include/rotosymmetry_decomposition_conditions.h"
#include "rotational_patch_include/GL_rotosymmetry.h"
#include <field_graph/mesh_preprocess.h>
// NEW: final smoothing of the paths
#include <field_graph/patch_optimize.h>
// NEW: closest points for the error colors
#include <Space_Query/triangle_grid_3D.h>
#include <new>
// NEW: symmetric decomposition (cut on a plane, mirror at the end)
#include <mesh_symmetry.h>
#include <plane3.h>

//

GLFWwindow *window;
std::string PathMesh;
std::string PathField;
std::string ProjectName;
UI::OrbitBall trackball;
ImVec4 clear_color = ImVec4(1.0f, 1.0f, 1.0f, 1.00f);
// ImVec4 mesh_color = ImVec4(0.79f, 0.9f, 0.87f, 1.00f);
float line_thick = 1.f;
int selected_rend_item = 5;

bool DrawInitalPos = false;
// bool DrawCandidates=false;

bool DrawSamplesPaths = false;
int DrawPatch = -1;
bool DrawPath = true;
bool showMesh = true;
bool showCross = true;
bool showSing = true;
bool has_graph = false;
bool has_init_patches = false;
// bool DrawTangentNode=false;
// bool DrawExitNode=false;
bool DrawCorners = false;
// bool DrawSides=false;
bool DrawRotSymmPatches = true;
bool DrawDualPatches = true;
// [Win32] Our example includes a copy of glfw3.lib pre-compiled with VS2010 to maximize ease of testing and compatibility with old VS compilers.
// To link with VS2010-era libraries, VS2015+ requires linking with legacy_stdio_definitions.lib, which we do using this pragma.
// Your own project should not be affected, as you are likely to link with a newer binary of GLFW that is adequate for your version of Visual Studio.
#if defined(_MSC_VER) && (_MSC_VER >= 1900) && !defined(IMGUI_DISABLE_WIN32_FUNCTIONS)
#pragma comment(lib, "legacy_stdio_definitions")
#endif

typedef double ScalarType;

// MESH DATA
bool loadedMesh = false;
std::vector<Geo::Point3<ScalarType>> VertPos;
std::vector<std::vector<int>> Connectivity;
std::vector<Geo::Point3<ScalarType>> FaceNormals;
std::vector<Geo::Point3<ScalarType>> VertNormals;
std::vector<std::vector<int>> NextF, NextE;
Geo::Box3<ScalarType> MeshBox;

// FIELD DATA
std::vector<Field::CrossF<ScalarType>> VertCurv;
std::vector<Field::CrossF<ScalarType>> FaceCurv;
bool has_cross_field = false;
ScalarType minQCrossVert, maxQCrossVert;
std::vector<int> SingIndex, SingValue;

Geo::TracingGraph<ScalarType> TGraph(Geo::GT_CrossField);

float drift_penalty = 100.f;
float maxAngle = 45.f;
int diffuse_step = 1;
int smooth_steps = 10;
int CurrN = 0;
int OldN = -1;
// std::vector<int> PathN;

Geo::CrossPathSampling<ScalarType> PathSampl(VertPos, Connectivity, TGraph, VertCurv, SingIndex, SingValue);

std::vector<Geo::Point3<ScalarType>> PathColors;
// NEW: the paths of the layout in black
void SetPathColors()
{
    PathColors = std::vector<Geo::Point3<ScalarType>>(PathSampl.SelectedPaths.size(),
                                                      Geo::Point3<ScalarType>(0, 0, 0));
}

std::vector<Geo::Point3<ScalarType>> FaceCol;
Geo::PatchManaging<ScalarType> PatchM(VertPos, Connectivity, VertCurv, TGraph, PathSampl.SelectedPaths);

int CurrCol = 0;
int OldCol = CurrCol;

// Geo::Point3<ScalarType> mesh_color(0.79, 0.9, 0.87);
Geo::Point3<ScalarType> mesh_color(1, 1, 1);

Geo::PatchDecomposer<ScalarType> PDeco(PatchM, PathSampl, VertCurv, FaceCurv);

std::vector<Geo::Point3<ScalarType>> SidesMidP;
// for debugging the marked parts
// std::vector<int> MarkedV;

int failed_trace = 0;
int tested_trace = 0;

bool single_boundary_cond = true;
bool disk_like_cond = true;
bool rot_symm_cond = true;
// bool single_sing_cond=false;
// bool match_sing_cond=true;
// NEW: the singularity conditions in the Conditions window (off by default)
bool single_sing_cond = false;
bool match_sing_cond = false;
// NEW: number of sides (corners) of a patch: at least MinSides (0..3),
// at most MaxSides (5..6, also the largest patch with a rotational dual);
// 0: no limit
int MinSides = 3;
int MaxSides = 5;
// bool use_uv=false;
// bool isometric_uv=false;
// bool conformal_uv=false;
// ScalarType max_uvDist=0.05;

// int MinSides=3;
// int MaxSides=6;
// ScalarType CCability=0;

//Geo::DualMeshingCondition<ScalarType> DualCond;
Geo::SingleBoundaryCondition<ScalarType> BCond;
Geo::DiskLikeCondition<ScalarType> DlikeCond;
RotSymmetryCondition<ScalarType> RotSymmCond(VertPos, Connectivity);
// NEW
Geo::SingleSingularityCondition<ScalarType> SingSingCond;
Geo::MathchSingularityCondition<ScalarType> MatchSingCond;
Geo::NumSidesCondition<ScalarType> SidesCond;

bool old_single_boundary_cond = single_boundary_cond;
bool old_disk_like_cond = disk_like_cond;
bool old_rot_symm_cond = rot_symm_cond;
ScalarType old_SymmErr = RotSymmCond.MaxErr;
// bool old_single_sing_cond=single_sing_cond;
// bool old_match_sing_cond=match_sing_cond;
bool old_single_sing_cond = single_sing_cond;
bool old_match_sing_cond = match_sing_cond;
int old_MinSides = MinSides;
int old_MaxSides = MaxSides;
// bool old_isometric_uv=isometric_uv;
// bool old_conformal_uv=conformal_uv;
// ScalarType old_max_uvDist=max_uvDist;

// int old_MinSides=MinSides;
// int old_MaxSides=MaxSides;
// ScalarType old_CCability=CCability;
float MaxErr = 0.1;
bool do_batch = false;

// NEW: field steps of the Batch Process: the field from the curvature
// (forced when there is no field: none loaded, or the half with symmetry)
// and its smoothing
bool init_by_curvature = true;
bool smooth_field = true;
bool field_loaded = false;
// NEW: final smoothing of all the paths at the end of the Batch Process (as
// MeshPatchDecomposition), passes of 5 steps each
bool final_smooth = true;
int final_smooth_passes = 2;
// NEW: save everything (as the command line batch) after the Batch Process
bool save_all_batch = false;
// NEW: the input mesh (reference of the error colors)
std::vector<Geo::Point3<ScalarType>> OrigVertPos;
std::vector<std::vector<int>> OrigConnectivity;
// NEW: the loaded field (each processing starts again from the input)
std::vector<Field::CrossF<ScalarType>> OrigVertCurv, OrigFaceCurv;
// NEW: render of the symmetry plane, colors of the error (target mesh per
// vertex, rotational patches per patch per vertex) and per patch
bool DrawSymmPlane = true;
std::vector<Geo::Point3<ScalarType>> TargetVertCol;
std::vector<std::vector<Geo::Point3<ScalarType>>> RotVertCol;
std::vector<Geo::Point3<ScalarType>> RotPatchCol;
// the field already processed (Process Field): the Batch Process uses it
bool field_processed = false;
bool Used_curv = true;

// NEW: no sharp features (needed by the preprocessing of the new library)
std::vector<std::pair<int, int>> Features;

// NEW: symmetric decomposition: the mesh cut on the plane x = 0 (as
// Tensostructures), only the positive half decomposed, the result mirrored
// (drawn and saved); off by default
bool UseSymmetry = false;
bool mesh_is_half = false;
bool DrawMirror = true;
Geo::Plane3<ScalarType> SymmetryPlane;

// OLD (the colors of the patches)
// void UpdateColor()
// {
//     bool has_uv = false;
//     std::vector<ScalarType> FaceVal;
//
//     switch (CurrCol)
//     {
//     case 0:
//         FaceCol = std::vector<Geo::Point3<ScalarType>>(Connectivity.size(), mesh_color);
//         break;
//     case 1:
//         PatchM.GetColorFaceByPatch(FaceCol);
//         break;
//     case 2:
//         PatchM.GetColorFaceIfDiskLike(FaceCol);
//         break;
//     case 3:
//         PatchM.GetColorByValence(FaceCol);
//         break;
//     case 4:
//         PDeco.GetColorBySolvedPatches(FaceCol);
//         break;
//     default:
//         FaceCol = std::vector<Geo::Point3<ScalarType>>(Connectivity.size(), mesh_color);
//         // code block
//     }
// }

// NEW: error colors: the target mesh by the distance of its vertices from
// the rotational patches, the rotational patches by the distance of their
// vertices from the input mesh; blue 0, red at the threshold (or more)
void ComputeErrorColors()
{
    const RotSymmetryCondidionData<ScalarType> &RD = RotSymmCond.OutputData();
    ScalarType Thr = RotSymmCond.MaxErr;
    if (Thr <= 0)
        Thr = MaxErr * MeshBox.Diag();
    Geo::Point3<ScalarType> NoData(0.7, 0.7, 0.7);

    // all the rotational patches in one mesh
    std::vector<Geo::Point3<ScalarType>> RotPos;
    std::vector<std::vector<int>> RotF;
    for (size_t i = 0; i < RD.SymmPData.size(); i++)
        AppendMesh(RotPos, RotF, RD.SymmPData[i].RotSymmPos3D, RD.SymmPData[i].RotSymmFaces);

    TargetVertCol = std::vector<Geo::Point3<ScalarType>>(VertPos.size(), NoData);
    if (!RotF.empty())
    {
        Geo::TriangleSpatialIndex<ScalarType> Grid;
        Grid.Init(RotPos, RotF);
        for (size_t i = 0; i < VertPos.size(); i++)
        {
            int ClosestF = -1;
            Geo::Point3<ScalarType> ClosestP;
            if (!Grid.GridClosest(RotPos, RotF, VertPos[i], MeshBox.Diag(), ClosestF, ClosestP))
                continue;
            ScalarType D = (ClosestP - VertPos[i]).Norm();
            TargetVertCol[i] = Geo::ColorRGBRamp<ScalarType>(Thr, 0, D);
        }
    }

    RotVertCol.clear();
    RotVertCol.resize(RD.SymmPData.size());
    if (OrigConnectivity.empty())
        return;
    Geo::TriangleSpatialIndex<ScalarType> OrigGrid;
    OrigGrid.Init(OrigVertPos, OrigConnectivity);
    for (size_t i = 0; i < RD.SymmPData.size(); i++)
    {
        const std::vector<Geo::Point3<ScalarType>> &P = RD.SymmPData[i].RotSymmPos3D;
        RotVertCol[i] = std::vector<Geo::Point3<ScalarType>>(P.size(), NoData);
        for (size_t j = 0; j < P.size(); j++)
        {
            int ClosestF = -1;
            Geo::Point3<ScalarType> ClosestP;
            if (!OrigGrid.GridClosest(OrigVertPos, OrigConnectivity, P[j], MeshBox.Diag(), ClosestF, ClosestP))
                continue;
            ScalarType D = (ClosestP - P[j]).Norm();
            RotVertCol[i][j] = Geo::ColorRGBRamp<ScalarType>(Thr, 0, D);
        }
    }
}

// NEW: the colors of the target mesh and of the rotational patches:
// 0 uniform, 1 by patch (the same color for a patch and its rotational
// patch), 2 error
void UpdateColor()
{
    FaceCol = std::vector<Geo::Point3<ScalarType>>(Connectivity.size(), mesh_color);
    TargetVertCol.clear();
    RotVertCol.clear();
    const RotSymmetryCondidionData<ScalarType> &RD = RotSymmCond.OutputData();
    RotPatchCol = std::vector<Geo::Point3<ScalarType>>(RD.SymmPData.size(),
                                                       Geo::Point3<ScalarType>(0.8, 0.8, 0.8));
    // (the patches of the current mesh only)
    bool has_patches = has_init_patches && (PatchM.NumPatches() > 0) &&
                       (PatchM.PData.OriginalFaceToPatch.size() == Connectivity.size());
    if ((CurrCol == 1) && has_patches)
    {
        PatchM.GetColorFaceByPatch(FaceCol);
        for (size_t i = 0; i < RotPatchCol.size(); i++)
            RotPatchCol[i] = Geo::ScatterColor<ScalarType>(PatchM.NumPatches(), i);
    }
    if (CurrCol == 2)
        ComputeErrorColors();
}

void InitGraph()
{
    Field::CrossF<ScalarType>::getMinMaxQ(FaceCurv, minQCrossVert, maxQCrossVert);
    GetFaceSingularities(FaceCurv, VertPos, Connectivity, NextF, NextE, SingIndex, SingValue);
    PatchM.SetSingularities(SingIndex, SingValue);

    Geo::TragingGraphFunctions<ScalarType>::InitFromVertCrossField(TGraph, VertPos, Connectivity, VertCurv,
                                                                   drift_penalty, maxAngle, diffuse_step);
    // NEW (as the graph of the new library is always initialized)
    Geo::PathFunctions<ScalarType>::DisableNonDirectableConnections(TGraph);
    TGraph.DeSelectAll(0);
    TGraph.SelectNoteType(Geo::ExitDomain, 0);
    TGraph.SelectNoteType(Geo::TangentDomain, 0);
}

bool UpdateConditions()
{
    bool has_changed = false;
    has_changed |= old_single_boundary_cond != single_boundary_cond;
    has_changed |= old_disk_like_cond != disk_like_cond;
    has_changed |= old_rot_symm_cond != rot_symm_cond;
    has_changed |= old_SymmErr != RotSymmCond.MaxErr;
    // has_changed|=old_single_sing_cond!=single_sing_cond;
    // has_changed|=old_match_sing_cond!=match_sing_cond;
    has_changed |= old_single_sing_cond != single_sing_cond;
    has_changed |= old_match_sing_cond != match_sing_cond;
    has_changed |= old_MinSides != MinSides;
    has_changed |= old_MaxSides != MaxSides;

    // has_changed|=old_MinSides!=MinSides;
    // has_changed|=old_MaxSides!=MaxSides;
    // has_changed|=old_CCability!=CCability;
    // has_changed|=isometric_uv!=old_isometric_uv;
    // has_changed|=conformal_uv!=old_conformal_uv;
    // has_changed|=max_uvDist!=old_max_uvDist;

    old_single_boundary_cond = single_boundary_cond;
    old_disk_like_cond = disk_like_cond;
    old_rot_symm_cond = rot_symm_cond;
    old_SymmErr = RotSymmCond.MaxErr;
    // old_single_sing_cond=single_sing_cond;
    // old_match_sing_cond=match_sing_cond;
    old_single_sing_cond = single_sing_cond;
    old_match_sing_cond = match_sing_cond;
    old_MinSides = MinSides;
    old_MaxSides = MaxSides;
    // old_MinSides=MinSides;
    // old_MaxSides=MaxSides;
    // old_CCability=CCability;

    // old_isometric_uv=isometric_uv;
    // old_conformal_uv=conformal_uv;
    // old_max_uvDist=max_uvDist;

    return has_changed;
}

void InitConditions()
{
    PDeco.ClearConditions();
    // PDeco.AddCondition(&DualCond);
    if (single_boundary_cond)
        PDeco.AddCondition(&BCond);
    if (disk_like_cond)
        PDeco.AddCondition(&DlikeCond);
    if (rot_symm_cond)
        PDeco.AddCondition(&RotSymmCond);
    // NEW
    if (single_sing_cond)
        PDeco.AddCondition(&SingSingCond);
    if (match_sing_cond)
        PDeco.AddCondition(&MatchSingCond);
    // NEW: sides; the rotational patch does not dualize patches with more
    // than MaxSides corners (6 without limit)
    SidesCond.minCornerNum = MinSides;
    SidesCond.maxCornerNum = MaxSides;
    if ((MinSides > 0) || (MaxSides > 0))
        PDeco.AddCondition(&SidesCond);
    RotSymmCond.MaxCorners = (MaxSides > 0) ? MaxSides : 6;
    
    PDeco.UpdateAllUnsolvedPatches();
}

void InitTracing()
{
    // PathN.clear();
    PathSampl.Init();
    // PathSampl.SampleCandidates();
    PathSampl.SampleCandidates(true);
}

void SampleCandidatePaths()
{
    // PathN.clear();
    // PathSampl.SampleCandidates();
    PathSampl.SampleCandidates(true);
}

// void AddAllPaths(bool upd_patches = true)
// {
//     // auto start = std::chrono::high_resolution_clock::now();
//     PathSampl.InsertAllPaths();
//     //    auto end = std::chrono::high_resolution_clock::now();
//     //    // Calculate the elapsed time
//     //    auto duration = std::chrono::duration_cast<std::chrono::microseconds>(end - start);
//     //    double elapsed_seconds = duration.count() * 1e-6; // Convert microseconds to seconds
//     //    std::cout << "Adding Paths Elapsed time: " << elapsed_seconds << " seconds " <<std::endl;

//     PathColors.resize(PathSampl.SelectedPaths.size());
//     Geo::ScatterColor<ScalarType>(PathColors);

//     std::vector<int> UpdatedPatches;
//     if (upd_patches)
//     {
//         PatchM.Update(UpdatedPatches);
//         PDeco.UpdateAllUnsolvedPatches();
//         CurrCol = 1;
//         UpdateColor();
//     }
// }

void SmoothPaths()
{
    Geo::Local_Param_Smooth<ScalarType>::UVSmoothParam UVP;
    std::vector<std::vector<int>> VertPaths;
    PathSampl.GetVertexSelectedPaths(VertPaths);

    for (size_t i = 0; i < VertPaths.size(); i++)
    {
        if (VertPaths[i].size() == 0)
            continue;
        for (int j = 0; j < (int)VertPaths[i].size() - 1; j++)
        {
            int IndexV0 = VertPaths[i][j];
            int IndexV1 = VertPaths[i][j + 1];
            std::pair<int, int> key(std::min(IndexV0, IndexV1),
                                    std::max(IndexV0, IndexV1));
            UVP.FeatureLines.push_back(key);
        }
    }
    UVP.Steps = smooth_steps;
    Geo::Local_Param_Smooth<ScalarType>::Smooth(VertPos, Connectivity, UVP);

    //    //update cross F poistion
    //    for (size_t i=0;i<VertCurv.size();i++)
    //        VertCurv[i].Pos=VertPos[i];

    AdaptFieldToMesh(VertPos, Connectivity, VertCurv, FaceCurv);

    PatchM.UpdateSubPatchPos();
    PatchM.InitVisualCornersEdges();
}

void InitPatches()
{
    PatchM.Init();
    InitConditions();
    PDeco.Init();
    PDeco.UpdateAllUnsolvedPatches();
}

int Nring = 3;

// SmoothParam<ScalarType> SParam;
// (renamed in the new library)
FieldSmoothParam<ScalarType> SParam;
float GlobalSmoothVal = SParam.GlobalSmoothVal;

void InitFieldByCurvature()
{
    ComputeCurvatureField<ScalarType>(VertPos, Connectivity, FaceNormals, VertNormals, VertCurv, FaceCurv, Nring);
    Field::CrossF<ScalarType>::getMinMaxQ(VertCurv, minQCrossVert, maxQCrossVert);
    GetFaceSingularities(FaceCurv, VertPos, Connectivity, NextF, NextE, SingIndex, SingValue);

    has_cross_field = true;
}

void SmoothGlobal()
{
    if (!has_cross_field)
        return;

    std::vector<Field::CrossF<ScalarType>> OldVCurv = VertCurv;
    std::vector<Field::CrossF<ScalarType>> OldFCurv = FaceCurv;

    SmoothGlobalPolyvector(VertPos, Connectivity, FaceNormals, FaceCurv, SParam);

    GetFaceSingularities(FaceCurv, VertPos, Connectivity, NextF, NextE, SingIndex, SingValue);
    SetVertCrossFromFace(VertPos, Connectivity, VertNormals, FaceCurv, VertCurv);

    RedistributeAnisotropy<ScalarType>(OldVCurv, VertCurv);
    RedistributeAnisotropy<ScalarType>(OldFCurv, FaceCurv);

    InitCrossFieldQualityAsAnisotropy<ScalarType>(VertCurv, 0);
    InitCrossFieldQualityAsAnisotropy<ScalarType>(FaceCurv, 0);
}

void UpdateAfterRemesh()
{
    // RemoveUnfererencedVert(VertPos,Connectivity);

    // std::cout<<"A"<<std::endl;
    ComputeNormals(VertPos, Connectivity, FaceNormals, VertNormals);
    Geo::getFFAdjacency(Connectivity, NextF, NextE);

    // std::cout<<"B"<<std::endl;
    InitCrossFieldQualityAsAnisotropy<ScalarType>(FaceCurv);

    // std::cout<<"C"<<std::endl;
    SetVertCrossFromFace(VertPos, Connectivity, VertNormals, FaceCurv, VertCurv);
    InitCrossFieldQualityAsAnisotropy<ScalarType>(VertCurv);

    // std::cout<<"D"<<std::endl;
    Field::CrossF<ScalarType>::getMinMaxQ(FaceCurv, minQCrossVert, maxQCrossVert);
    GetFaceSingularities(FaceCurv, VertPos, Connectivity, NextF, NextE, SingIndex, SingValue);
    PatchM.SetSingularities(SingIndex, SingValue);
    UpdateColor();
    // std::cout<<"E"<<std::endl;
}

int min_sing_distance = 1;

// NEW: the positive half of the mesh (the vertices closer than a tenth of the
// average edge snapped on the plane, as the quadrangulator); the field is
// computed again on it
void CutHalf()
{
    std::vector<int> CutCorners;
    ScalarType Tolerance = AvgEdgeLen(VertPos, Connectivity) * (ScalarType)0.1;
    Geo::MeshSymmetry<ScalarType>::CutMeshWithSymmetryPlane(
        VertPos, Connectivity, Features, CutCorners, SymmetryPlane, Tolerance);
    mesh_is_half = true;
    ComputeNormals(VertPos, Connectivity, FaceNormals, VertNormals);
    Geo::getFFAdjacency(Connectivity, NextF, NextE);
    if (has_cross_field)
        std::cout << "Symmetry: field computed again on the half" << std::endl;
    has_cross_field = false;
    VertCurv.clear();
    FaceCurv.clear();
    UpdateColor();
}

// NEW: patches, rotational patches, the ones within the max error, error of
// the fit (fraction of the diagonal)
int NumPatchesRes = 0, NumRotPatchesRes = 0, NumSolvedRes = 0;
ScalarType MaxFitErr = 0, AvgFitErr = 0;
void PrintResults()
{
    std::vector<ScalarType> PatchErr;
    RotSymmCond.GetPatchErrors(PatchM, PatchErr);
    NumPatchesRes = PatchErr.size();
    NumRotPatchesRes = 0;
    NumSolvedRes = 0;
    MaxFitErr = 0;
    AvgFitErr = 0;
    for (size_t i = 0; i < PatchErr.size(); i++)
    {
        if (PatchErr[i] < 0)
            continue;
        NumRotPatchesRes++;
        MaxFitErr = std::max(MaxFitErr, PatchErr[i]);
        AvgFitErr += PatchErr[i];
    }
    if (NumRotPatchesRes > 0)
        AvgFitErr /= NumRotPatchesRes;
    MaxFitErr /= MeshBox.Diag();
    AvgFitErr /= MeshBox.Diag();
    for (size_t i = 0; i < PatchM.NumPatches(); i++)
        if ((!PatchM.isEmpty(i)) && RotSymmCond.IsSolved(PatchM, i))
            NumSolvedRes++;
    std::cout << "Patches: " << NumPatchesRes << " rotational: " << NumRotPatchesRes
              << " within the max error: " << NumSolvedRes << std::endl;
    std::cout << "Fit error (diag): max " << MaxFitErr << " avg " << AvgFitErr << std::endl;
}

// NEW: the field as chosen in the interface: with symmetry the half first,
// then the field from the curvature (if chosen or if there is none) and its
// smoothing; done by the Batch Process or by the Process Field button
// NEW: the graph, the sampler, the patch manager and the decomposer rebuilt
// in place, keeping the parameters of the interface (as ResetState of
// MeshPatchDecomposition): they keep data of the previous run (e.g. the paths
// fixed by the removal, the parameters the decomposer changes during the
// run), so a new run did not give the same result
void ResetDecomposition()
{
    int NumSamples = PathSampl.NumSamples;
    bool dynamicUpdates = PathSampl.dynamicUpdates;
    bool add_only_where_needed = PDeco.add_only_where_needed;
    bool stop_when_solved = PDeco.stop_when_solved;
    bool relax_paths = PDeco.relax_paths;
    bool split_removal = PDeco.split_removal;
    bool dynamic_smooth = PDeco.dynamic_smooth;
    auto dynamics_smooth_steps = PDeco.dynamics_smooth_steps;

    PDeco.~PatchDecomposer<ScalarType>();
    PatchM.~PatchManaging<ScalarType>();
    PathSampl.~CrossPathSampling<ScalarType>();
    TGraph.~TracingGraph<ScalarType>();
    new (&TGraph) Geo::TracingGraph<ScalarType>(Geo::GT_CrossField);
    new (&PathSampl) Geo::CrossPathSampling<ScalarType>(VertPos, Connectivity, TGraph, VertCurv, SingIndex, SingValue);
    new (&PatchM) Geo::PatchManaging<ScalarType>(VertPos, Connectivity, VertCurv, TGraph, PathSampl.SelectedPaths);
    new (&PDeco) Geo::PatchDecomposer<ScalarType>(PatchM, PathSampl, VertCurv, FaceCurv);

    PathSampl.NumSamples = NumSamples;
    PathSampl.dynamicUpdates = dynamicUpdates;
    PDeco.add_only_where_needed = add_only_where_needed;
    PDeco.stop_when_solved = stop_when_solved;
    PDeco.relax_paths = relax_paths;
    PDeco.split_removal = split_removal;
    PDeco.dynamic_smooth = dynamic_smooth;
    PDeco.dynamics_smooth_steps = dynamics_smooth_steps;
}

// NEW: back to the input mesh and field: the half of the symmetry, the
// refinement around the singularities and the final smoothing change the mesh,
// so before a run without symmetry (or any new run) used the modified one
void RestoreInput()
{
    if (OrigConnectivity.empty())
        return;
    VertPos = OrigVertPos;
    Connectivity = OrigConnectivity;
    Features.clear();
    mesh_is_half = false;
    ComputeNormals(VertPos, Connectivity, FaceNormals, VertNormals);
    Geo::getFFAdjacency(Connectivity, NextF, NextE);
    RotSymmCond.ClearAll();
    // (also the fits of the previous run: each run from scratch)
    RotSymmCond.FitCache.clear();
    ResetDecomposition();
    has_init_patches = false;
    has_graph = false;
    PathSampl.SelectedPaths.clear();
    PathColors.clear();
    VertCurv.clear();
    FaceCurv.clear();
    has_cross_field = false;
    SingIndex.clear();
    SingValue.clear();
    if (field_loaded)
    {
        VertCurv = OrigVertCurv;
        FaceCurv = OrigFaceCurv;
        has_cross_field = true;
        GetFaceSingularities(FaceCurv, VertPos, Connectivity, NextF, NextE, SingIndex, SingValue);
        PatchM.SetSingularities(SingIndex, SingValue);
    }
    UpdateColor();
}

// (before: the half also by the Process Field button, not refined)
// void ProcessField()
// {
//     RestoreInput();
//     if (UseSymmetry && (!mesh_is_half))
//         CutHalf();
//     bool from_curvature = init_by_curvature || (!has_cross_field);
//     if (from_curvature)
//         InitFieldByCurvature();
//     if (smooth_field)
//         SmoothGlobal();
//     has_cross_field = true;
//     Used_curv = from_curvature;
//     field_processed = true;
//     UpdateColor();
// }

// NEW: the field as chosen in the interface: from the curvature (if chosen
// or if there is none) and its smoothing. The symmetry only in the Batch
// Process (Batch: true): as the quadrangulator (QuadRegionRemesher::ComputeField),
// the half cut with MeshSymmetry, refined for the field computation, the field
// computed on it, then refined for the connections
bool field_is_half = false;
void ProcessField(bool Batch = false)
{
    RestoreInput();
    bool cut = UseSymmetry && Batch;
    if (cut)
    {
        CutHalf();
        Geo::RefineForTracing<ScalarType>::RefineForFieldComputation(VertPos, Connectivity, Features,
                                                                     true, false, false);
        ComputeNormals(VertPos, Connectivity, FaceNormals, VertNormals);
        Geo::getFFAdjacency(Connectivity, NextF, NextE);
    }
    bool from_curvature = init_by_curvature || (!has_cross_field);
    if (from_curvature)
        InitFieldByCurvature();
    // (the features of the half, as the quadrangulator; none without symmetry)
    SParam.Features = Features;
    if (smooth_field)
        SmoothGlobal();
    if (cut)
    {
        Geo::RefineForTracing<ScalarType>::RefineForConnection(VertPos, Connectivity, FaceCurv, Features,
                                                               45, false, false);
        UpdateAfterRemesh();
    }
    has_cross_field = true;
    Used_curv = from_curvature;
    field_processed = true;
    field_is_half = cut;
    UpdateColor();
}

// NEW: tangent smoothing of the mesh with all the paths as feature lines
// (PatchOptimize::SmoothPaths, as MeshPatchDecomposition), then the field
// and the patches updated
void FinalSmoothPaths(int Passes)
{
    std::vector<std::vector<int>> VertPaths;
    PathSampl.GetVertexSelectedPaths(VertPaths);
    for (int i = 0; i < Passes; i++)
        Geo::PatchOptimize<ScalarType>::SmoothPaths(VertPos, Connectivity, VertPaths, Features);
    ComputeNormals(VertPos, Connectivity, FaceNormals, VertNormals);
    for (size_t i = 0; i < VertCurv.size(); i++)
        VertCurv[i].Pos = VertPos[i];
    AdaptFieldToMesh(VertPos, Connectivity, VertCurv, FaceCurv);
    PatchM.UpdateSubPatchPos();
    PatchM.InitVisualCornersEdges();
}

void BatchProcess()
{
    // NEW: before, without -rot_err the threshold was never set in batch (all
    // the patches accepted)
    RotSymmCond.MaxErr = (ScalarType)MaxErr * MeshBox.Diag();
    RotSymmCond.ClearAll();

    // NEW: the field (if not already processed with the Process Field
    // button)
    // (a previous run changed the mesh: from the input again)
    // (the symmetry only here: a field of the Process Field button is on the
    // whole mesh)
    if ((!field_processed) || has_init_patches || (UseSymmetry != field_is_half))
        ProcessField(true);

    // // NEW: symmetry, only the positive half (the field from its curvature)
    // if (UseSymmetry && (!mesh_is_half))
    //     CutHalf();

    // if (!has_cross_field)
    // {
    //     InitFieldByCurvature();
    //     SmoothGlobal();
    //     has_cross_field = true;
    // }
    // else
    //     SmoothGlobal();
    // (in ProcessField)

    // Geo::TracingPreprocess<ScalarType>::RefineCloseSingFaces(VertPos, Connectivity,
    //                                                          FaceCurv, SingIndex,
    //                                                          min_sing_distance);
    // (new signature: with the features)
    Geo::TracingPreprocess<ScalarType>::RefineCloseSingFaces(VertPos, Connectivity,
                                                             FaceCurv, Features, SingIndex,
                                                             min_sing_distance);
    UpdateAfterRemesh();

    InitGraph();
    has_graph = true;

    // InitTracing();
    // InitPatches();
    // (new library: PDeco.Init initializes the sampler again, so the patches
    // first; BatchDecompose samples the candidates by itself)
    InitPatches();
    has_init_patches = true;

    // PDeco.AddAllPaths();

    // AddAllPaths();

    // PDeco.RemovePaths();
    // (new library: the add / remove of AddAllPaths + RemovePaths is
    // BatchDecompose, with the features and the singularity intervals; the
    // options of the interface as before)
    bool remove_batch = true;
    PDeco.BatchDecompose(remove_batch);
    // NEW: the corners of the patches within the limits of SIDES (at its end
    // the decomposer fixes them only within its defaults, 3..6)
    PatchM.FixWrongValencePatches((MinSides > 0) ? MinSides : 3,
                                  (MaxSides > 0) ? MaxSides : 6);
    // NEW: all the paths smoothed (the dynamic smoothing only around each
    // path when it is added or moved)
    if (final_smooth)
        FinalSmoothPaths(final_smooth_passes);

    RotSymmCond.ReupdateAll(PatchM);
    PathColors.resize(PathSampl.SelectedPaths.size());
    // Geo::ScatterColor<ScalarType>(PathColors);
    SetPathColors();
    UpdateColor();
    PrintResults();

    showCross = false;
    DrawPath = false;
    showMesh = false;
    showSing = false;
    DrawRotSymmPatches = true;
    DrawDualPatches = true;
    // (patches colored, the target mesh and its rotational patches alike)
    CurrCol = 1;
    OldCol = CurrCol;
    UpdateColor();
    //    std::cout << "*** INIT GRAPHS *** " <<std::endl;
    //    auto start = std::chrono::high_resolution_clock::now();
    //    InitGraph();
    //    auto end0 = std::chrono::high_resolution_clock::now();
    //    auto elapsed0 = std::chrono::duration_cast<std::chrono::microseconds>(end0 - start);

    //    std::cout << "*** INIT PATCHES *** " <<std::endl;
    //    InitPatches();
    //    auto end1 = std::chrono::high_resolution_clock::now();
    //    auto elapsed1 = std::chrono::duration_cast<std::chrono::microseconds>(end1 - end0);

    //    std::cout << "*** INIT TRACING *** " <<std::endl;
    //    InitTracing();
    //    auto end2 = std::chrono::high_resolution_clock::now();
    //    auto elapsed2 = std::chrono::duration_cast<std::chrono::microseconds>(end2 - end1);

    //    std::cout << "*** ADD ALL PATHS *** " <<std::endl;
    //    AddAllPaths(false);
    //    auto end3 = std::chrono::high_resolution_clock::now();
    //    auto elapsed3 = std::chrono::duration_cast<std::chrono::microseconds>(end3 - end2);

    //    std::cout << "*** UPDATING PATCHES *** " <<std::endl;
    //    std::vector<int> UpdatedPatches;
    //    PatchM.Update(UpdatedPatches);
    //    CurrCol=1;
    //    UpdateColor();
    //    PatchM.CompactEmptyPatches();

    //    auto end4 = std::chrono::high_resolution_clock::now();
    //    auto elapsed4 = std::chrono::duration_cast<std::chrono::microseconds>(end4 - end3);

    //    std::cout << "*** SMOOTH PATCHES *** " <<std::endl;
    //    SmoothPaths();
    //    auto end5 = std::chrono::high_resolution_clock::now();
    //    auto elapsed5 = std::chrono::duration_cast<std::chrono::microseconds>(end5 - end4);

    //    //PatchM.InitVisualCornersEdges();

    //    double elapsed_seconds0 = elapsed0.count() * 1e-6; // Convert microseconds to seconds
    //    double elapsed_seconds1 = elapsed1.count() * 1e-6; // Convert microseconds to seconds
    //    double elapsed_seconds2 = elapsed2.count() * 1e-6; // Convert microseconds to seconds
    //    double elapsed_seconds3 = elapsed3.count() * 1e-6; // Convert microseconds to seconds
    //    double elapsed_seconds4 = elapsed4.count() * 1e-6; // Convert microseconds to seconds
    //    double elapsed_seconds5 = elapsed5.count() * 1e-6; // Convert microseconds to seconds

    //    showCross=false;

    //    std::cout << "*** TIMINGS (sec) *** " <<std::endl;
    //    std::cout << "* Init Graph Elapsed time: " << elapsed_seconds0 <<std::endl;
    //    std::cout << "* Init Patches: " << elapsed_seconds1 <<std::endl;
    //    std::cout << "* Init Tracing: " << elapsed_seconds2  <<std::endl;
    //    std::cout << "* Adding Paths: " << elapsed_seconds3  <<std::endl;
    //    std::cout << "* Updating Patches: " << elapsed_seconds4  <<std::endl;
    //    std::cout << "* Smooth Patches: " << elapsed_seconds5  <<std::endl;
}

void LoadMesh(const std::string &path)
{
    //    oss<<"Loading "<<path.c_str()<<std::endl;
    loadedMesh = LoadOBJ(path, VertPos, Connectivity, true);
    if (loadedMesh)
    {
        std::cout << "Loaded " << Connectivity.size() << " faces " << VertPos.size() << " vertices" << std::endl;
        MeshBox.Init(VertPos);
        ComputeNormals(VertPos, Connectivity, FaceNormals, VertNormals);
        Geo::getFFAdjacency(Connectivity, NextF, NextE);
        // NEW
        OrigVertPos = VertPos;
        OrigConnectivity = Connectivity;

        // std::cout<<"FNorm 0 "<<FaceNormals.size()<<std::endl;
    }
    else
        std::cout << "Mesh not loaded" << std::endl;

    UpdateColor();
}

void LoadField(const std::string &path)
{
    // std::cout<<"Loading Field"<<path.c_str()<<std::endl;
    has_cross_field = ReadField(VertPos, Connectivity, path, VertCurv, FaceCurv);
    if (VertCurv.size() == 0)
    {
        SetVertCrossFromFace(VertPos, Connectivity, VertNormals, FaceCurv, VertCurv);
        InitCrossFieldQualityAsAnisotropy<ScalarType>(VertCurv);
    }
    if (FaceCurv.size() == 0)
    {
        SetFaceCrossVectorFromVert(Connectivity, FaceNormals, VertCurv, FaceCurv);
        InitCrossFieldQualityAsAnisotropy<ScalarType>(FaceCurv);
    }
    if (has_cross_field)
    {
        // NEW
        OrigVertCurv = VertCurv;
        OrigFaceCurv = FaceCurv;
        std::cout << "Loaded Field" << std::endl;
        showCross = true;
        showSing = true;

        Field::CrossF<ScalarType>::getMinMaxQ(FaceCurv, minQCrossVert, maxQCrossVert);
        GetFaceSingularities(FaceCurv, VertPos, Connectivity, NextF, NextE, SingIndex, SingValue);
        PatchM.SetSingularities(SingIndex, SingValue);
    }
    else
        std::cout << "Field not loaded" << std::endl;
}

static void glfw_error_callback(int error, const char *description)
{
    fprintf(stderr, "Glfw Error %d: %s\n", error, description);
}

static void cursor_position_callback(GLFWwindow *window, double xpos, double ypos)
{
    if (ImGui::GetIO().WantCaptureMouse)
        return;

    int display_w, display_h;
    glfwGetFramebufferSize(window, &display_w, &display_h);
    float xscale, yscale;
    glfwGetWindowContentScale(window, &xscale, &yscale);
    xpos *= xscale;
    ypos *= yscale;
    ypos = (display_h)-ypos;
    trackball.MouseMove((int)xpos, (int)ypos);
}

void mouse_button_callback(GLFWwindow *window, int button, int action, int mods)
{
    (void)mods;
    if (ImGui::GetIO().WantCaptureMouse)
        return;

    int display_w, display_h;
    glfwGetFramebufferSize(window, &display_w, &display_h);
    float xscale, yscale;
    glfwGetWindowContentScale(window, &xscale, &yscale);
    double xpos, ypos;
    glfwGetCursorPos(window, &xpos, &ypos);
    xpos *= xscale;
    ypos *= yscale;
    ypos = (display_h)-ypos;

    if (button == GLFW_MOUSE_BUTTON_LEFT && action == GLFW_PRESS)
        trackball.MouseDown((int)xpos, (int)ypos, UI::OrbitBall::BUTTON_LEFT);

    if (button == GLFW_MOUSE_BUTTON_LEFT && action == GLFW_RELEASE)
        trackball.MouseUp((int)xpos, (int)ypos, UI::OrbitBall::BUTTON_LEFT);
}

void scroll_callback(GLFWwindow *window, double xoffset, double yoffset)
{
    (void)window;
    (void)xoffset;
    trackball.MouseWheel(yoffset);
}

void key_callback(GLFWwindow *window, int key, int scancode, int action, int mods)
{
    (void)window;
    (void)scancode;
    (void)mods;

    if (key == GLFW_KEY_LEFT_CONTROL && action == GLFW_PRESS)
        trackball.ButtonDown(UI::OrbitBall::KEY_CTRL);
    if (key == GLFW_KEY_LEFT_CONTROL && action == GLFW_RELEASE)
        trackball.ButtonUp(UI::OrbitBall::KEY_CTRL);
}

void InitGLFW_Window()
{
    if (!glfwInit())
    {
        // std::cout<<"Error Initializing GLFW"<<std::endl;
        exit(0);
    }
    // return 1;

    // window = glfwCreateWindow(1280, 720, "Dear ImGui GLFW+OpenGL2 example", NULL, NULL);
    window = glfwCreateWindow(1280, 720, "Rotational Patches", NULL, NULL);
    // if (window == NULL)
    //     return 1;
    if (window == NULL)
    {
        // std::cout<<"Error Initializing GLFW Window"<<std::endl;
        exit(0);
    }

    glfwMakeContextCurrent(window);
    glfwSwapInterval(1); // Enable vsync

    // Setup window
    glfwSetErrorCallback(glfw_error_callback);
    glfwSetCursorPosCallback(window, cursor_position_callback);
    glfwSetMouseButtonCallback(window, mouse_button_callback);
    glfwSetScrollCallback(window, scroll_callback);
    glfwSetKeyCallback(window, key_callback);
}

void InitIMGui()
{
    // Setup Dear ImGui context
    IMGUI_CHECKVERSION();
    ImGui::CreateContext();
    ImGuiIO &io = ImGui::GetIO();
    (void)io;
    // io.ConfigFlags |= ImGuiConfigFlags_NavEnableKeyboard;     // Enable Keyboard Controls

    // Setup Dear ImGui style
    ImGui::StyleColorsClassic();

    // Setup Platform/Renderer backends
    ImGui_ImplGlfw_InitForOpenGL(window, true);
    ImGui_ImplOpenGL2_Init();
}

void SetFieldBar()
{
    ImGui::Begin("Field Smoothing", NULL, ImGuiWindowFlags_AlwaysAutoResize); // Create a window called "Hello, world!" and append into it.

    //    if (ImGui::RadioButton("Line F", lineF)) {
    //        lineF = true;
    //        crossF = false;
    //        SParam.NDir=2;
    //    }
    //    ImGui::SameLine();
    //    if (ImGui::RadioButton("Cross F", crossF)) {
    //        lineF = false;
    //        crossF = true;
    //        SParam.NDir=4;
    //    }

    ImGui::SliderInt("Ring", &Nring, 2, 5, "%d", ImGuiSliderFlags_AlwaysClamp);
    if (ImGui::Button("Init By Curvature"))
    {
        if (loadedMesh)
            InitFieldByCurvature();
    }

    //    // Create a slider for the float value
    //    ImGui::SliderFloat("Top Fix", &TopIntevalFix, 0.0f, 0.3f);
    //    SParam.TopIntevalFix= (ScalarType) TopIntevalFix;

    //    //        ImGui::SliderFloat("Top Fix",&TopIntevalFix, 0, 0.3, "%2.f",ImGuiSliderFlags_AlwaysClamp);
    //    //        SParam.TopIntevalFix= (ScalarType) TopIntevalFix;

    ImGui::SliderFloat("Smoothness", &GlobalSmoothVal, 50, 500, "%1.f", ImGuiSliderFlags_AlwaysClamp);
    SParam.GlobalSmoothVal = GlobalSmoothVal;

    //    if (ImGui::Button("Batch Process"))
    //    {
    //        BatchProcess();
    //    }

    if (has_cross_field)
    {
        if (ImGui::Button("Smooth Field"))
        {
            if (loadedMesh)
                SmoothGlobal();
        }
        // ImGui::SameLine();

        //        if (ImGui::Button("Save Field"))
        //        {
        //            if (loadedMesh)
        //                SaveField();
        //        }
    }
    ImGui::End();
}

// OLD render window
// void SetRenderBar()
// {
//     ImGui::Begin("Render", NULL, ImGuiWindowFlags_AlwaysAutoResize); // Create a window called "Hello, world!" and append into it.
//
//     ImGui::Separator();
//     ImGui::TextColored(ImVec4(1, 0, 1, 1), "DRAW MESH");
//     ImGui::Checkbox("Draw Mesh", &showMesh);
//     ImGui::Checkbox("Draw Cross", &showCross);
//     ImGui::Checkbox("Draw Paths", &DrawPath);
//     ImGui::Checkbox("Draw Singularities", &showSing);
//     ImGui::Checkbox("Draw Corners", &DrawCorners);
//     ImGui::Checkbox("Draw Dual", &DrawDualPatches);
//     ImGui::Checkbox("Draw RotSymm", &DrawRotSymmPatches);
//     // NEW
//     if (mesh_is_half)
//         ImGui::Checkbox("Draw Mirror", &DrawMirror);
//
//     // ImGui::Checkbox("Draw Sides", &DrawSides);
//     // ImGui::Checkbox("Draw Candidates", &DrawCandidates);
//
//     ImGui::Separator();
//     ImGui::TextColored(ImVec4(1, 0, 1, 1), "DRAW ROT SYMM");
//     ImGui::Checkbox("Draw Symm Patches", &DrawRotSymmPatches);
//     ImGui::SetNextItemWidth(50);
//     ImGui::InputInt("Draw Patch", &DrawPatch);
//     DrawPatch = std::min(PatchM.NumPatches() - 1, DrawPatch);
//     // if (ImGui::Button("Export Patch"))
//     // {
//     //     WriteOBJ("exportPatch.obj",
//     //             PatchM.PData.SubPatchVertPos[DrawPatch],
//     //             PatchM.PData.SubPatchFaces[DrawPatch]);
//
//     // }
//     // ImGui::Checkbox("Draw Tangent Node", &DrawTangentNode);
//     // ImGui::TextColored(ImVec4(1, 0, 1, 1), "DRAW GRAPH");
//     // ImGui::Checkbox("Draw Exit Node", &DrawExitNode);
//     // ImGui::Checkbox("Draw Tangent Node", &DrawTangentNode);
//     ImGui::TextColored(ImVec4(1, 0, 1, 1), "COLOR PATCHES");
//     static const char *itemsShape[] = {"Uniform",
//                                        "By Patch",
//                                        "if Disk",
//                                        "Valence",
//                                        "Unsolved"};
//     ImGui::SetNextItemWidth(100);
//     ImGui::Combo("Color Patches", &CurrCol, itemsShape, IM_ARRAYSIZE(itemsShape));
//     if (CurrCol != OldCol)
//     {
//         UpdateColor();
//         OldCol = CurrCol;
//     }
//     ImGui::End();
// }

// NEW render window
void SetRenderBar()
{
    ImGui::Begin("Render", NULL, ImGuiWindowFlags_AlwaysAutoResize);

    ImGui::TextColored(ImVec4(1, 0, 1, 1), "DRAW");
    ImGui::Checkbox("Draw Target Mesh", &showMesh);
    if (ImGui::IsItemHovered())
        ImGui::SetTooltip("the mesh being decomposed, with the paths of the layout");
    ImGui::Checkbox("Draw Rotational Patches", &DrawRotSymmPatches);
    if (UseSymmetry)
    {
        ImGui::Checkbox("Draw Symmetry Plane", &DrawSymmPlane);
        if (mesh_is_half)
            ImGui::Checkbox("Draw Mirror", &DrawMirror);
    }

    ImGui::Separator();
    ImGui::TextColored(ImVec4(1, 0, 1, 1), "COLOR");
    static const char *itemsShape[] = {"Uniform", "By Patch", "Error"};
    ImGui::SetNextItemWidth(120);
    ImGui::Combo("Color", &CurrCol, itemsShape, IM_ARRAYSIZE(itemsShape));
    if (ImGui::IsItemHovered())
        ImGui::SetTooltip("Error: distance of the target mesh from the rotational patches and of the rotational patches from the input mesh, blue 0, red at the threshold");
    if (CurrCol != OldCol)
    {
        UpdateColor();
        OldCol = CurrCol;
    }

    if (ImGui::TreeNode("Advanced##render"))
    {
        ImGui::Checkbox("Draw Field", &showCross);
        ImGui::Checkbox("Draw Singularities", &showSing);
        ImGui::Checkbox("Draw Dual", &DrawDualPatches);
        ImGui::SetNextItemWidth(80);
        ImGui::InputInt("Draw Patch", &DrawPatch);
        if (ImGui::IsItemHovered())
            ImGui::SetTooltip("only this rotational patch (-1: all)");
        DrawPatch = std::max(-1, DrawPatch);
        DrawPatch = std::min((int)RotSymmCond.OutputData().SymmPData.size() - 1, DrawPatch);
        ImGui::TreePop();
    }
    ImGui::End();
}

// RotSymmetryCondidionData<ScalarType> RotDataTest;

// void RotTest()
// {
//     RotDataTest.Clear();
//     RotDataTest.AllocateNew();
//     //     Geo::Point3<ScalarType> pointP,AxisVector,maxminEigenValues;
// 	// 	ScalarType error;
// 	// 	std::vector<Geo::Point3<ScalarType>> VertRot;
// 	// 	std::vector<std::vector<int>> FacesRot;

//     //     std::vector<std::vector<Geo::Point3<ScalarType>>> PerPatchRotSymmFaceNorm;
//     // std::vector<std::vector<Geo::Point3<ScalarType>>> PerPatchRotSymmVertNorm;
//     // std::vector<ScalarType> PerPatchError;
//     // std::vector<Geo::Point3<ScalarType> > PerPatchAnchorP;
// 	// std::vector<Geo::Point3<ScalarType> > PerPatchAxisVector;
// 	// std::vector<Geo::Point3<ScalarType> > PerPatchmaxminEigenValues;

//     RotoSymmetry<ScalarType>::MeshToRotPatch(VertPos,
//                                              Connectivity,
//                                              RotDataTest.SymmPData[0].AnchorP,
//                                              RotDataTest.SymmPData[0].AxisVector,
//                                              RotDataTest.SymmPData[0].maxminEigenValues,
//                                              RotDataTest.SymmPData[0].Error,
//                                              RotDataTest.SymmPData[0].RotSymmPos3D,
//                                              RotDataTest.SymmPData[0].RotSymmFaces);

//     // WriteOBJ("testsym.obj",RotDataTest.SymmPData.PerPatchRotSymmPos3D[0],
//     //                         RotDataTest.SymmPData.PerPatchRotSymmFaces[0]);

//     RotDataTest.UpdateNormalBox(0);

// }

std::string MeshName;

void SaveDualPatches(std::string BasePath = std::string(""))
{
    std::vector<std::vector<Geo::Point3<ScalarType>>> DualPatchVert;
    std::vector<std::vector<std::vector<int>>> DualPatchFaces;
    // RotSymmCond.GetAllDualPatches(DualPatchVert, DualPatchFaces);
    // (with symmetry mirrored: a dual patch on the plane joined to its mirror)
    RotSymmCond.GetAllDualPatches(DualPatchVert, DualPatchFaces,
                                  mesh_is_half ? &SymmetryPlane : NULL);

    for (size_t i = 0; i < DualPatchVert.size(); i++)
    {
        std::string FinalMFilename = BasePath + ProjectName;
        if (!BasePath.empty())
            FinalMFilename = BasePath + "/" + MeshName;

        std::string IDX = std::to_string(i);
        FinalMFilename.append(IDX);
        FinalMFilename.append("_dual.obj");
        std::cout << "Saving to:" << FinalMFilename.c_str() << std::endl;
        WriteOBJ(FinalMFilename.c_str(), DualPatchVert[i], DualPatchFaces[i]);
    }
}

// OLD interface (one window "Decompose"), replaced by SetToolsBar and
// SetConditionsBar
// void SetDecomposeBar()
// {
//     // ImGui::Begin("Decompose", NULL, ImGuiWindowFlags_AlwaysAutoResize); // Create a window called "Hello, world!" and append into it.
//     ImGui::Begin("Tools", NULL, ImGuiWindowFlags_AlwaysAutoResize);
//
//     // if (ImGui::Button("test rot"))
//     // {
//     //   RotTest();
//     // }
//     // NEW: results of the last decomposition
//     if (NumPatchesRes > 0)
//     {
//         ImGui::Text("Patches: %d  Rotational: %d  Within Max Error: %d",
//                     NumPatchesRes, NumRotPatchesRes, NumSolvedRes);
//         ImGui::Text("Fit error (diag) Max: %.4f  Avg: %.4f", MaxFitErr, AvgFitErr);
//     }
//     if (ImGui::Button("BATCH PROCESS"))
//     {
//         BatchProcess();
//     }
//     ImGui::SameLine();
//     // NEW: symmetric decomposition (plane x = 0), before the batch
//     ImGui::Checkbox("Symmetry", &UseSymmetry);
//     if (ImGui::IsItemHovered())
//         ImGui::SetTooltip("decompose the half on the positive side of the plane x = 0, then mirror (the field is computed on the half)");
//
//     // NEW: the field (was the Field Smoothing window), done by the Batch
//     // Process
//     ImGui::Separator();
//     ImGui::TextColored(ImVec4(1, 0, 1, 1), "FIELD");
//     // (no field to use: none loaded, or the half with symmetry)
//     bool field_available = field_loaded && (!UseSymmetry);
//     if (!field_available)
//         init_by_curvature = true;
//     ImGui::Checkbox("Init By Curvature", &init_by_curvature);
//     if (!field_available)
//         init_by_curvature = true;
//     if (ImGui::IsItemHovered())
//         ImGui::SetTooltip(field_available ? "compute the field from the curvature instead of the loaded one"
//                                           : "no field loaded (or symmetry): always from the curvature");
//     if (ImGui::TreeNode("Advanced##curvature"))
//     {
//         ImGui::SetNextItemWidth(120);
//         ImGui::SliderInt("Ring", &Nring, 2, 5, "%d", ImGuiSliderFlags_AlwaysClamp);
//         ImGui::TreePop();
//     }
//     ImGui::Checkbox("Smooth Field", &smooth_field);
//     if (ImGui::IsItemHovered())
//         ImGui::SetTooltip("global smoothing of the field (also of a loaded one)");
//     if (ImGui::TreeNode("Advanced##smooth"))
//     {
//         ImGui::SetNextItemWidth(120);
//         ImGui::SliderFloat("Smoothness", &GlobalSmoothVal, 50, 500, "%1.f", ImGuiSliderFlags_AlwaysClamp);
//         SParam.GlobalSmoothVal = GlobalSmoothVal;
//         ImGui::TreePop();
//     }
//     ImGui::Separator();
//
//     ImGui::SetNextItemWidth(80);
//     ImGui::InputInt("Sing Dist", &min_sing_distance);
//     ImGui::InputInt("Initial Sample", &PathSampl.NumSamples);
//     ImGui::Checkbox("Split Only Non-Quad", &RotSymmCond.OnlyNonQuad);
//
//     ImGui::TextColored(ImVec4(0, 0, 1, 1), "topology");
//     ImGui::Checkbox("1 Boundary", &single_boundary_cond);
//     ImGui::SameLine();
//     ImGui::Checkbox("Disk Like", &disk_like_cond);
//     ImGui::Checkbox("Roto Symmetry", &rot_symm_cond);
//     // float MaxErr = RotSymmCond.MaxErr;
//     ImGui::InputFloat("RotoSymm Error", &MaxErr);
//     RotSymmCond.MaxErr = (ScalarType)MaxErr * MeshBox.Diag();
//     ImGui::InputInt("Num Samples", &RotSymmCond.NumSamples);
//     ImGui::InputInt("Num ControlP", &RotSymmCond.NuMControlP);
//     // NEW: dual of all the patches together, the split edges shared by two
//     // patches merged (as few T-junctions as possible); the patches checked
//     // again on it
//     ImGui::Checkbox("Merge Dual Splits", &RotSymmCond.GlobalDual);
//     if (ImGui::IsItemHovered())
//         ImGui::SetTooltip("dual of all the patches together, the split of a side shared by two patches merged (fewer T-junctions); the patches are checked again on it");
//     if (RotSymmCond.GlobalDual)
//     {
//         ImGui::SameLine();
//         ImGui::Checkbox("During Decomposition", &RotSymmCond.GlobalCheck);
//         if (ImGui::IsItemHovered())
//             ImGui::SetTooltip("off: the splits merged only at the end (faster), the decomposition checks the dual of each patch alone");
//     }
//
//     if (!has_cross_field)
//     {
//         ImGui::End();
//         return;
//     }
//
//     ImGui::TextColored(ImVec4(1, 0, 1, 1), "INIT");
//     //  ImGui::Separator();
//
//     // ImGui::TextColored(ImVec4(1, 0, 1, 1), "PREPROCESS");
//
//     if (ImGui::Button("Refine Sing"))
//     {
//         // Geo::TracingPreprocess<ScalarType>::RefineCloseSingFaces(VertPos, Connectivity,
//         //                                                          FaceCurv, SingIndex,
//         //                                                          min_sing_distance);
//         Geo::TracingPreprocess<ScalarType>::RefineCloseSingFaces(VertPos, Connectivity,
//                                                                  FaceCurv, Features, SingIndex,
//                                                                  min_sing_distance);
//         assert(FaceCurv.size() == Connectivity.size());
//         UpdateAfterRemesh();
//         // WriteOBJ("refined_test.obj",VertPos,Connectivity);
//     }
//
//     ImGui::SliderFloat("Drift", &drift_penalty, 0, 1000);
//     ImGui::SliderFloat("Max Angle", &maxAngle, 0, 90);
//     ImGui::InputInt("Diffuse Step", &diffuse_step);
//     if (ImGui::Button("Init Graph"))
//     {
//         InitGraph();
//         has_graph = true;
//         showCross = false;
//     }
//     if (!has_graph)
//     {
//         ImGui::End();
//         return;
//     }
//
//     if (ImGui::Button("Init Tracing"))
//     {
//         // InitTracing();
//         // InitPatches();
//         // (new library: PDeco.Init initializes the sampler again, so the
//         // patches first, then the candidates)
//         InitPatches();
//         InitTracing();
//         has_init_patches = true;
//     }
//     if (!has_init_patches)
//     {
//         ImGui::End();
//         return;
//     }
//     //    if (ImGui::Button("Init Patches"))
//     //    {
//     //        InitPatches();
//     //    }
//
//     ImGui::Separator();
//     ImGui::TextColored(ImVec4(1, 0, 1, 1), "PATH SAMPLING");
//
//     ImGui::Checkbox("Dynamic Update", &PathSampl.dynamicUpdates);
//     ImGui::Checkbox("Only Where Needed", &PDeco.add_only_where_needed);
//     ImGui::Checkbox("Stop When Solved", &PDeco.stop_when_solved);
//     ImGui::Checkbox("Dynamic Smooth", &PDeco.dynamic_smooth);
//
//     // ImGui::TextColored(ImVec4(0, 0, 1, 1), "structure");
//     // ImGui::Checkbox("Darts", &PDeco.allow_darts);
//     // ImGui::SameLine();
//     // ImGui::Checkbox("Concave", &PDeco.allow_concave);
//
//     // ImGui::TextColored(ImVec4(0, 0, 1, 1), "singularity");
//     // ImGui::Checkbox("1 Sing Patch", &single_sing_cond);
//     // ImGui::SameLine();
//     // ImGui::Checkbox("Sing Match", &match_sing_cond);
//
//     // ImGui::TextColored(ImVec4(0, 0, 1, 1), "sides");
//     // ImGui::SetNextItemWidth(50);
//     // ImGui::InputInt("Min Sides",&MinSides,0);
//     // ImGui::SameLine();
//     // ImGui::SetNextItemWidth(50);
//     // ImGui::InputInt("Max Sides",&MaxSides,0);
//
//     // ImGui::TextColored(ImVec4(0, 0, 1, 1), "shape");
//     // ImGui::SetNextItemWidth(100);
//     // float CCAbilityf=CCability;
//     // ImGui::InputFloat("CC Ability", &CCAbilityf);
//     // CCability=(ScalarType)CCAbilityf;
//
//     // ImGui::TextColored(ImVec4(0, 0, 1, 1), "UV");
//
//     // // Use ImGui::RadioButton for each option
//     // ImGui::Checkbox("UV", &use_uv);
//     // if (!use_uv)
//     // {
//     //     isometric_uv=false;
//     //     conformal_uv=false;
//     // }
//     // ImGui::SameLine();
//     // if (ImGui::RadioButton("Isometric", isometric_uv)) {
//     //     isometric_uv = true;
//     //     conformal_uv = false;
//     // }
//     // ImGui::SameLine();
//     // if (ImGui::RadioButton("Conformal", conformal_uv)) {
//     //     isometric_uv = false;
//     //     conformal_uv = true;
//     // }
//
//     // float max_uvDistf=max_uvDist;
//     // ImGui::SetNextItemWidth(100);
//     // ImGui::InputFloat("Max UV Distortion", &max_uvDistf);
//     // max_uvDist=max_uvDistf;
//
//     //    ImGui::SetNextItemWidth(100);
//     //    float CCAbilityf=CCability;
//     //    ImGui::InputFloat("CC Ability", &CCAbilityf);
//     //    CCability=(ScalarType)CCAbilityf;
//
//     //    ImGui::TextColored(ImVec4(0, 0, 1, 1), "shape");
//     //    ImGui::SetNextItemWidth(100);
//     //    float CCAbilityf=CCability;
//     //    ImGui::InputFloat("CC Ability", &CCAbilityf);
//     //    CCability=(ScalarType)CCAbilityf;
//
//     bool needUpdate = UpdateConditions();
//     if (needUpdate)
//         InitConditions();
//     //    if (ImGui::Button("Add One"))
//     //    {
//     //        PathSampl.AddNextPath();
//     //        PathColors.resize(PathSampl.SelectedPaths.size());
//     //        Geo::ScatterColor<ScalarType>(PathColors);
//     //        std::vector<int> UpdatedPatches;
//     //        PatchM.Update(UpdatedPatches);
//     //        UpdateColor();
//     //        //PatchM.InitVisualCornersEdges();
//     //    }
//
//     //    if (ImGui::Button("Add All Paths"))
//     //        AddAllPaths();
//
//     if (ImGui::Button("Add Next"))
//     {
//         // bool terminated = false;
//         // bool solved = false;
//         // PDeco.AddNext(solved, terminated);
//         // (renamed in the new library)
//         bool all_solved = false;
//         bool added_sample = false;
//         PDeco.AddNextCandidate(all_solved, added_sample);
//
//         PathColors.resize(PathSampl.SelectedPaths.size());
//         Geo::ScatterColor<ScalarType>(PathColors);
//         UpdateColor();
//     }
//     // (no more in the new library)
//     // ImGui::SameLine();
//     // if (ImGui::Button("Resample"))
//     // {
//     //     PDeco.RetraceOnUnsolved();
//     // }
//     ImGui::SameLine();
//     if (ImGui::Button("Remove"))
//     {
//         PDeco.RemoveNextIfPossible();
//
//         PathColors.resize(PathSampl.SelectedPaths.size());
//         Geo::ScatterColor<ScalarType>(PathColors);
//         UpdateColor();
//     }
//     if (ImGui::Button("Split"))
//     {
//         PathSampl.SplitPaths();
//         PathColors.resize(PathSampl.SelectedPaths.size());
//         Geo::ScatterColor<ScalarType>(PathColors);
//         UpdateColor();
//     }
//
//     if (ImGui::Button("Reupdate All"))
//     {
//         RotSymmCond.ReupdateAll(PatchM);
//         PathColors.resize(PathSampl.SelectedPaths.size());
//         Geo::ScatterColor<ScalarType>(PathColors);
//         UpdateColor();
//         PrintResults();
//     }
//
//     ImGui::End();
// }

// NEW: section names in magenta, condition names in yellow (as the other
// applications)
static const ImVec4 GUISectionColor(1, 0, 1, 1);
static const ImVec4 GUIConditionColor(1, 1, 0, 1);

// field options of the last processed field (a change: processed again)
bool old_init_by_curvature = init_by_curvature;
bool old_smooth_field = smooth_field;
bool old_UseSymmetry = UseSymmetry;
int old_Nring = Nring;
float old_GlobalSmoothVal = GlobalSmoothVal;

// (defined below)
void SaveAllResults();
void SaveSubMeshes();
void SavePatches();
void SaveField();
void SaveMesh();
extern int elapsed_time;

// NEW: the steps one by one (section of the Tools window)
void SetStepByStep()
{
    if (ImGui::Button("Process Field") && loadedMesh)
    {
        ProcessField();
        showCross = true;
        showSing = true;
    }
    if (ImGui::IsItemHovered())
        ImGui::SetTooltip("the field as in FIELD on the whole mesh, to see it before the Batch Process (that uses it without symmetry; with symmetry the Batch Process cuts the half, refines it and computes the field again)");

    if (!has_cross_field)
        return;
    // (as the Batch Process up to the decomposition: refine close
    // singularities, graph, patches and candidate paths; was Refine Sing,
    // Init Graph, Init Tracing)
    if (ImGui::Button("Init Tracing"))
    {
        Geo::TracingPreprocess<ScalarType>::RefineCloseSingFaces(VertPos, Connectivity,
                                                                 FaceCurv, Features, SingIndex,
                                                                 min_sing_distance);
        UpdateAfterRemesh();
        InitGraph();
        has_graph = true;
        showCross = false;
        // (new library: PDeco.Init initializes the sampler again, so the
        // patches first, then the candidates)
        InitPatches();
        InitTracing();
        has_init_patches = true;
    }
    if (!has_init_patches)
        return;

    ImGui::Checkbox("Dynamic Update", &PathSampl.dynamicUpdates);
    ImGui::Checkbox("Only Where Needed", &PDeco.add_only_where_needed);
    ImGui::Checkbox("Stop When Solved", &PDeco.stop_when_solved);
    // (Dynamic Smooth in PATCH STRUCTURE)

    if (ImGui::Button("Add Next"))
    {
        bool all_solved = false;
        bool added_sample = false;
        PDeco.AddNextCandidate(all_solved, added_sample);
        PathColors.resize(PathSampl.SelectedPaths.size());
        // Geo::ScatterColor<ScalarType>(PathColors);
        SetPathColors();
        UpdateColor();
    }
    ImGui::SameLine();
    if (ImGui::Button("Remove"))
    {
        PDeco.RemoveNextIfPossible();
        PathColors.resize(PathSampl.SelectedPaths.size());
        // Geo::ScatterColor<ScalarType>(PathColors);
        SetPathColors();
        UpdateColor();
    }
    ImGui::SameLine();
    if (ImGui::Button("Split"))
    {
        PathSampl.SplitPaths();
        PathColors.resize(PathSampl.SelectedPaths.size());
        // Geo::ScatterColor<ScalarType>(PathColors);
        SetPathColors();
        UpdateColor();
    }
    if (ImGui::Button("Reupdate All"))
    {
        RotSymmCond.ReupdateAll(PatchM);
        PathColors.resize(PathSampl.SelectedPaths.size());
        // Geo::ScatterColor<ScalarType>(PathColors);
        SetPathColors();
        UpdateColor();
        PrintResults();
    }

}

// window with the tools: batch, field, graph, step by step
void SetToolsBar()
{
    ImGui::Begin("Tools", NULL, ImGuiWindowFlags_AlwaysAutoResize);

    // results of the last decomposition
    if (NumPatchesRes > 0)
    {
        ImGui::Text("Patches: %d  Rotational: %d  Within Max Error: %d",
                    NumPatchesRes, NumRotPatchesRes, NumSolvedRes);
        ImGui::Text("Fit error (diag) Max: %.4f  Avg: %.4f", MaxFitErr, AvgFitErr);
        ImGui::Separator();
    }

    if (ImGui::Button("BATCH PROCESS"))
    {
        // (timed, as the command line batch, and saved if asked)
        auto t0 = std::chrono::high_resolution_clock::now();
        BatchProcess();
        auto t1 = std::chrono::high_resolution_clock::now();
        elapsed_time = std::chrono::duration_cast<std::chrono::milliseconds>(t1 - t0).count();
        if (save_all_batch)
            SaveAllResults();
    }
    ImGui::SameLine();
    // (symmetric decomposition, plane x = 0)
    ImGui::Checkbox("Symmetry", &UseSymmetry);
    if (ImGui::IsItemHovered())
        ImGui::SetTooltip("decompose the half on the positive side of the plane x = 0, then mirror (only in the Batch Process: the half cut and refined as the quadrangulator, the field computed on it)");
    ImGui::SameLine();
    ImGui::Checkbox("Save All", &save_all_batch);
    if (ImGui::IsItemHovered())
        ImGui::SetTooltip("after the Batch Process save everything in the output folder, as the command line batch");

    // FIELD (was the Field Smoothing window), done by the Batch Process
    ImGui::Separator();
    ImGui::TextColored(GUISectionColor, "FIELD");
    // (no field to use: none loaded, or the half with symmetry)
    bool field_available = field_loaded && (!UseSymmetry);
    // if (!field_available)
    //     init_by_curvature = true;
    // ImGui::Checkbox("Init By Curvature", &init_by_curvature);
    // if (!field_available)
    //     init_by_curvature = true;
    // (the choice is kept: before, turning Symmetry on set it to true for
    // good, so after turning Symmetry off the loaded field was not used any
    // more and the result was different; when no field can be used it is
    // shown on and disabled, ProcessField uses the curvature anyway)
    if (field_available)
        ImGui::Checkbox("Init By Curvature", &init_by_curvature);
    else
    {
        bool forced = true;
        ImGui::BeginDisabled();
        ImGui::Checkbox("Init By Curvature", &forced);
        ImGui::EndDisabled();
    }
    if (ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled))
        ImGui::SetTooltip(field_available ? "compute the field from the curvature instead of the loaded one"
                                          : "no field loaded (or symmetry): always from the curvature");
    if (ImGui::TreeNode("Advanced##curvature"))
    {
        ImGui::SetNextItemWidth(120);
        ImGui::SliderInt("Ring", &Nring, 2, 5, "%d", ImGuiSliderFlags_AlwaysClamp);
        ImGui::TreePop();
    }
    ImGui::Checkbox("Smooth Field", &smooth_field);
    if (ImGui::IsItemHovered())
        ImGui::SetTooltip("global smoothing of the field (also of a loaded one)");
    if (ImGui::TreeNode("Advanced##smooth"))
    {
        ImGui::SetNextItemWidth(120);
        ImGui::SliderFloat("Smoothness", &GlobalSmoothVal, 50, 500, "%1.f", ImGuiSliderFlags_AlwaysClamp);
        SParam.GlobalSmoothVal = GlobalSmoothVal;
        ImGui::TreePop();
    }
    // (a change of the options: the Batch Process processes the field again)
    if ((old_init_by_curvature != init_by_curvature) || (old_smooth_field != smooth_field) ||
        (old_UseSymmetry != UseSymmetry) || (old_Nring != Nring) ||
        (old_GlobalSmoothVal != GlobalSmoothVal))
        field_processed = false;
    old_init_by_curvature = init_by_curvature;
    old_smooth_field = smooth_field;
    old_UseSymmetry = UseSymmetry;
    old_Nring = Nring;
    old_GlobalSmoothVal = GlobalSmoothVal;

    // PATCH STRUCTURE: dual and optimization of the decomposition
    ImGui::Separator();
    ImGui::TextColored(GUISectionColor, "PATCH STRUCTURE");
    ImGui::Checkbox("Split Only Non-Quad", &RotSymmCond.OnlyNonQuad);
    if (ImGui::IsItemHovered())
        ImGui::SetTooltip("the quad patches are fitted as they are, the others split in quads by their dual");
    // (as the other applications)
    ImGui::Checkbox("Relax Paths", &PDeco.relax_paths);
    if (ImGui::IsItemHovered())
        ImGui::SetTooltip("optimization of the paths at the end of the decomposition: they are moved to spread them, then the ones not needed are removed");
    ImGui::SameLine();
    ImGui::Checkbox("Split When Remove", &PDeco.split_removal);
    if (ImGui::IsItemHovered())
        ImGui::SetTooltip("in the final removal try also to split the paths (slower)");
    ImGui::Checkbox("Dynamic Smooth", &PDeco.dynamic_smooth);
    if (ImGui::IsItemHovered())
        ImGui::SetTooltip("smooth the mesh around each added (or relaxed) path");
    if (PDeco.dynamic_smooth)
    {
        ImGui::SameLine();
        ImGui::SetNextItemWidth(80);
        ImGui::InputInt("Steps##dynsmooth", &PDeco.dynamics_smooth_steps);
        PDeco.dynamics_smooth_steps = std::max(PDeco.dynamics_smooth_steps, 1);
    }
    ImGui::Checkbox("Final Smooth", &final_smooth);
    if (ImGui::IsItemHovered())
        ImGui::SetTooltip("at the end of the Batch Process all the paths smoothed (the rotational patches are fitted after)");
    if (final_smooth)
    {
        ImGui::SameLine();
        ImGui::SetNextItemWidth(80);
        ImGui::InputInt("Passes##finalsmooth", &final_smooth_passes);
        final_smooth_passes = std::max(final_smooth_passes, 1);
    }

    // GRAPH
    ImGui::Separator();
    if (ImGui::TreeNode("Advanced Graph"))
    {
        ImGui::SetNextItemWidth(80);
        ImGui::InputInt("Min Sing Distance", &min_sing_distance);
        min_sing_distance = std::max(min_sing_distance, 0);
        if (ImGui::IsItemHovered())
            ImGui::SetTooltip("minimum distance between two singularities, in edges: the faces around closer singularities are refined, so that the paths can pass between them");
        ImGui::SetNextItemWidth(80);
        ImGui::InputInt("Initial Sample", &PathSampl.NumSamples);
        if (ImGui::IsItemHovered())
            ImGui::SetTooltip("candidate paths traced at the beginning");
        ImGui::SetNextItemWidth(120);
        ImGui::SliderFloat("Drift", &drift_penalty, 0, 1000);
        ImGui::SetNextItemWidth(120);
        ImGui::SliderFloat("Max Angle", &maxAngle, 0, 90);
        ImGui::SetNextItemWidth(80);
        ImGui::InputInt("Diffuse Step", &diffuse_step);
        ImGui::TreePop();
    }

    // STEP BY STEP (closed by default)
    ImGui::Separator();
    if (ImGui::CollapsingHeader("STEP BY STEP"))

    // NEW: SAVE (was the Export window, without the smoothing)
    ImGui::Separator();
    if (ImGui::CollapsingHeader("SAVE"))
    {
        if (ImGui::Button("SAVE ALL"))
            SaveAllResults();
        if (ImGui::IsItemHovered())
            ImGui::SetTooltip("as the command line batch: the output folder with the setup and all the results");
        ImGui::TextDisabled("next to the input:");
        if (ImGui::Button("Dual Submesh"))
            SaveDualPatches();
        ImGui::SameLine();
        if (ImGui::Button("SubMeshes"))
            SaveSubMeshes();
        ImGui::SameLine();
        if (ImGui::Button("Patches"))
            SavePatches();
        ImGui::SameLine();
        if (ImGui::Button("Field"))
            SaveField();
        ImGui::SameLine();
        if (ImGui::Button("Mesh"))
            SaveMesh();
    }

    ImGui::End();
}

// window with the conditions of the decomposition (one boundary and disk
// like: always on, not shown)
void SetConditionsBar()
{
    ImGui::Begin("Conditions", NULL, ImGuiWindowFlags_AlwaysAutoResize);

    ImGui::TextColored(GUIConditionColor, "ROTATIONAL PATCH");
    ImGui::Checkbox("Use##rot", &rot_symm_cond);
    ImGui::SameLine();
    ImGui::SetNextItemWidth(100);
    ImGui::InputFloat("RotoSymm Error", &MaxErr, 0, 0, "%.3f");
    if (ImGui::IsItemHovered())
        ImGui::SetTooltip("max distance of the rotational patches from the surface (fraction of the bbox diagonal)");
    RotSymmCond.MaxErr = (ScalarType)MaxErr * MeshBox.Diag();
    // (visible, not in Advanced)
    // NEW: how the dual splits the patches
    static const char *SplitItems[] = {"CC-ability", "Angle", "Equal Side",
                                       "Quadrangulation", "Pitagora", "Middle"};
    int SplitP = (int)RotSymmCond.SplitPolicy;
    ImGui::SetNextItemWidth(130);
    if (ImGui::Combo("Dual Split", &SplitP, SplitItems, IM_ARRAYSIZE(SplitItems)))
        RotSymmCond.SplitPolicy = (typename RotSymmetryCondition<ScalarType>::DualSplitPolicy)SplitP;
    if (ImGui::IsItemHovered())
        ImGui::SetTooltip("CC-ability: split edges from the Catmull-Clark ratios; Middle: split edges at the middle of the sides, central vertex by the angles; the others: split edges and central vertex that make the quads of the dual as regular as possible (angles, equal sides, quadrangulation quality, Pitagora). The singularities are never fixed");
    if (ImGui::TreeNode("Advanced##rot"))
    {
        ImGui::SetNextItemWidth(80);
        ImGui::InputInt("Num Samples", &RotSymmCond.NumSamples);
        if (ImGui::IsItemHovered())
            ImGui::SetTooltip("samples per direction used by the fit");
        ImGui::SetNextItemWidth(80);
        ImGui::InputInt("Num ControlP", &RotSymmCond.NuMControlP);
        if (ImGui::IsItemHovered())
            ImGui::SetTooltip("control points of the B-spline profile curve");
        ImGui::Checkbox("Verbose", &RotSymmCond.writeDebug);
        if (ImGui::IsItemHovered())
            ImGui::SetTooltip("the prints of each fit (iterations and errors)");
        ImGui::Checkbox("Merge Dual Splits", &RotSymmCond.GlobalDual);
        if (ImGui::IsItemHovered())
            ImGui::SetTooltip("dual of all the patches together, the split of a side shared by two patches merged (no T-junctions from the splits); the patches are checked on it");
        ImGui::TreePop();
    }

    ImGui::Separator();
    ImGui::TextColored(GUIConditionColor, "SIDES");
    ImGui::SetNextItemWidth(80);
    ImGui::InputInt("Min Sides", &MinSides);
    MinSides = std::max(0, std::min(MinSides, 3));
    if (ImGui::IsItemHovered())
        ImGui::SetTooltip("minimum number of corners of a patch (at most 3, 0: no limit)");
    ImGui::SetNextItemWidth(80);
    ImGui::InputInt("Max Sides", &MaxSides);
    if (MaxSides != 0)
        MaxSides = std::max(5, std::min(MaxSides, 6));
    if (ImGui::IsItemHovered())
        ImGui::SetTooltip("maximum number of corners of a patch (5 or 6, 0: no limit = 6, the largest valence of the dual)");

    ImGui::Separator();
    ImGui::TextColored(GUIConditionColor, "SINGULARITIES");
    ImGui::Checkbox("Single Singularity", &single_sing_cond);
    if (ImGui::IsItemHovered())
        ImGui::SetTooltip("at most one singularity of the field inside a patch");
    ImGui::Checkbox("Match Singularities", &match_sing_cond);
    if (ImGui::IsItemHovered())
        ImGui::SetTooltip("the singularities of the field must match the ones of the patch layout");

    // (applied at once if the patches are already there)
    bool needUpdate = UpdateConditions();
    if (needUpdate && has_init_patches)
        InitConditions();

    ImGui::End();
}

void SaveSubMeshes()
{
    std::string subMeshFilename = ProjectName;
    subMeshFilename.append("_submesh.obj");
    PDeco.SaveSubMeshes(subMeshFilename);
}

void SavePatches()
{
    std::string PatchFilename = ProjectName;
    PatchFilename.append("_layout.patch");
    PDeco.SavePatchesLayout(PatchFilename);
}

void SaveField()
{
    std::string FinalFieldFilename = ProjectName;
    FinalFieldFilename.append("_layout.ffield");
    WriteField(FinalFieldFilename.c_str(), VertCurv, FaceCurv);
}

// (BasePath: path and name without the suffix; default next to the input)
void SaveMesh(std::string BasePath)
{
    // std::string FinalMFilename = ProjectName;
    std::string FinalMFilename = BasePath;
    FinalMFilename.append("_layout.obj");
    // WriteOBJ(FinalMFilename.c_str(), VertPos, Connectivity);
    // NEW: with symmetry the whole mirrored mesh (and the half)
    if (mesh_is_half)
    {
        // WriteOBJ((ProjectName + "_layout_half.obj").c_str(), VertPos, Connectivity);
        WriteOBJ((BasePath + "_layout_half.obj").c_str(), VertPos, Connectivity);
        std::vector<Geo::Point3<ScalarType>> FullPos = VertPos;
        std::vector<std::vector<int>> FullFaces = Connectivity;
        std::set<int> MiddleV;
        MirrorMesh<ScalarType>(FullPos, FullFaces, SymmetryPlane, MiddleV);
        RemoveDuplicatedVert(FullPos, FullFaces);
        WriteOBJ(FinalMFilename.c_str(), FullPos, FullFaces);
    }
    else
        WriteOBJ(FinalMFilename.c_str(), VertPos, Connectivity);
}

void SaveMesh() { SaveMesh(ProjectName); }

void SaveAll()
{
    SaveSubMeshes();
    SavePatches();
    SaveField();
    SaveMesh();
}

void SetExportBar()
{
    ImGui::Begin("Export", NULL, ImGuiWindowFlags_AlwaysAutoResize); // Create a window called "Hello, world!" and append into it.

    ImGui::InputInt("Smooth Steps", &smooth_steps);
    if (ImGui::Button("Smooth"))
        SmoothPaths();

    // if (ImGui::Button("Extract Dual"))
    //     Geo::DualPatch<ScalarType>::ExtractDual(VertPos,Connectivity,PatchM,SidesMidP);
    // PatchM.ExtractDual();

    ImGui::Separator();
    ImGui::TextColored(ImVec4(1, 0, 1, 1), "SAVE");
    if (ImGui::Button("Dual Submesh"))
        SaveDualPatches();

    if (ImGui::Button("SubMeshes"))
        SaveSubMeshes();

    ImGui::SameLine();
    if (ImGui::Button("Patches"))
        SavePatches();

    ImGui::SameLine();
    if (ImGui::Button("Field"))
        SaveField();

    ImGui::SameLine();
    if (ImGui::Button("Mesh"))
        SaveMesh();

    if (ImGui::Button("Save All Data"))
        SaveAll();

    ImGui::End();
}

void DrawScene();

void GLDrawMesh()
{
    int display_w, display_h;
    glfwGetFramebufferSize(window, &display_w, &display_h);
    glViewport(0, 0, display_w, display_h);
    glClearColor(clear_color.x * clear_color.w, clear_color.y * clear_color.w, clear_color.z * clear_color.w, clear_color.w);
    glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);

    glEnable(GL_LIGHTING);
    glEnable(GL_LIGHT0);

    glEnable(GL_NORMALIZE);
    glEnable(GL_COLOR_MATERIAL);
    glEnable(GL_CULL_FACE);
    glEnable(GL_DEPTH_TEST);

    glMatrixMode(GL_PROJECTION);
    glLoadIdentity();

    gluPerspective(40, (GLdouble)display_w / (GLdouble)display_h, 0.1, 100);
    glMatrixMode(GL_MODELVIEW);
    glLoadIdentity();
    gluLookAt(0, 0, 3.5f, 0, 0, 0, 0, 1, 0);

    trackball.GetView();

    trackball.Apply();
    // if (showTrackBall)
    //     trackball.DrawPostApply();

    glDisable(GL_CULL_FACE);
    glPolygonMode(GL_FRONT_AND_BACK, GL_FILL);
    glLightModeli(GL_LIGHT_MODEL_TWO_SIDE, GL_TRUE);

    GLDraw::glScale(3 / MeshBox.Diag());
    GLDraw::glTranslate(-MeshBox.Center());

    DrawScene();

    // NEW: the symmetry plane
    if (UseSymmetry && DrawSymmPlane)
        GLDraw::glDrawPlane<ScalarType>(SymmetryPlane, MeshBox.Diag() * (ScalarType)0.6,
                                        Geo::Point3<ScalarType>(0.3, 0.6, 1));

    // NEW: the mirrored half (only drawn: the data are the half)
    if (mesh_is_half && DrawMirror)
    {
        Geo::Point3<ScalarType> O = SymmetryPlane.Project(Geo::Point3<ScalarType>(0, 0, 0));
        Geo::Point3<ScalarType> N = SymmetryPlane.Direction();
        glPushMatrix();
        GLDraw::glTranslate(O);
        glScaled(1 - 2 * N.X * N.X, 1 - 2 * N.Y * N.Y, 1 - 2 * N.Z * N.Z);
        GLDraw::glTranslate(-O);
        DrawScene();
        glPopMatrix();
    }
}

// (the drawing of GLDrawMesh, in a function to draw the mirror too)
void DrawScene()
{
    if (showMesh)
    {
        // glColor4f(mesh_color.x * mesh_color.w, mesh_color.y * mesh_color.w, mesh_color.z * mesh_color.w, mesh_color.w);
        glPushAttrib(GL_ALL_ATTRIB_BITS);
        glLineWidth(line_thick);
        GLDraw::glColor(Geo::Point3<ScalarType>(0, 0, 0));
        GLDraw::GLDrawBorders<ScalarType>(VertPos, Connectivity, NextF, 5);

        // GLDraw::DrawSurfaceMesh<ScalarType>(VertPos, Connectivity, FaceNormals, VertNormals, true, true, true, false, GLDraw::TRTriangle, &FaceCol);
        // GLDraw::DrawSurfaceMesh<ScalarType>(VertPos, Connectivity, FaceNormals, VertNormals, true, false, true, false, GLDraw::TRTriangle, &FaceCol);
        // NEW: the colors of the current mesh (error: per vertex)
        if ((FaceCol.size() != Connectivity.size()) ||
            ((CurrCol == 2) && (TargetVertCol.size() != VertPos.size())))
            UpdateColor();
        if (CurrCol == 2)
            GLDraw::DrawSurfaceMesh<ScalarType>(VertPos, Connectivity, FaceNormals, VertNormals, true, false, true, false, GLDraw::TRTriangle, NULL, &TargetVertCol);
        else
            GLDraw::DrawSurfaceMesh<ScalarType>(VertPos, Connectivity, FaceNormals, VertNormals, true, false, true, false, GLDraw::TRTriangle, &FaceCol);
        glPopAttrib();
    }

    if (has_cross_field)
    {
        ScalarType scaleVal = MeshBox.Diag() * (ScalarType)0.02;
        if (showCross)
            // GLDraw::DrawCrossFields<ScalarType>(VertCurv,scaleVal,maxQCrossVert,minQCrossVert);
            GLDraw::DrawCrossFields<ScalarType>(FaceCurv, scaleVal, maxQCrossVert, minQCrossVert);

        if (showSing)
            GLDraw::DrawSingularity<ScalarType>(VertPos, SingIndex, SingValue);
    }

    // GLGraphDraw::GLCrossFieldGraph<ScalarType>::DrawNodes(TGraph,VertCurv,PathN,MeshBox.Diag()*0.005);

    GLGraphDraw::GLCrossFieldGraph<ScalarType>::PathDrawParam PDParam;
    PDParam.DrawPath = true;
    // if (DrawPath)
    // NEW: the paths always with the target mesh, once there are patches
    if (showMesh && has_init_patches)
        GLGraphDraw::GLCrossFieldGraph<ScalarType>::DrawPaths(TGraph, VertCurv, PathSampl.SelectedPaths, MeshBox.Diag() * 0.005,
                                                              PDParam, PathColors);

    PDParam.DrawPath = false;

    if (DrawCorners)
        GLGraphDraw::GLDrawPatchData<ScalarType>::DrawCorners(PatchM);

    // if (DrawSides)
    //     GLGraphDraw::GLDrawPatchData<ScalarType>::DrawSides(PatchM);

    if (DrawInitalPos)
    {
        std::vector<int> StartIDX;
        PathSampl.GetStartingNodes(StartIDX);
        GLDraw::DrawVertices(VertPos, StartIDX);
    }

    // if (DrawCandidates)
    //     GLGraphDraw::GLDrawPatchData<ScalarType>::DrawCandidates(PathSampl,MeshBox.Diag()*0.005);

    // GL_Rotosymmetry<ScalarType>::GLDraw(RotDataTest,0.01);

    // GL_Rotosymmetry<ScalarType>::GLDraw(RotSymmCond.RotData, 0.01, DrawDualPatches, DrawRotSymmPatches, DrawPatch);
    // (the merged dual if computed)
    // GL_Rotosymmetry<ScalarType>::GLDraw(RotSymmCond.OutputData(), 0.01, DrawDualPatches, DrawRotSymmPatches, DrawPatch);
    // NEW: with the colors of the patches / of the error
    if (RotPatchCol.size() != RotSymmCond.OutputData().SymmPData.size())
        UpdateColor();
    GL_Rotosymmetry<ScalarType>::GLDraw(RotSymmCond.OutputData(), 0.01, DrawDualPatches, DrawRotSymmPatches, DrawPatch,
                                        &RotPatchCol, (CurrCol == 2) ? &RotVertCol : NULL);

    // GLDraw::DrawPoints(SidesMidP);

    //     GLGraphDraw::GLCrossFieldGraph<ScalarType>::DrawNodesOfType(TGraph,VertCurv,
    //                                                                 Geo::ExitDomain,MeshBox.Diag()*0.005);
    // bool DrawSamplesPaths=false;
}

std::string folderProjectName;
std::string commandLine;
int elapsed_time = 0;

bool SaveSetup()
{
    // ScalarType SmoothF=SParam.GlobalSmoothVal;
    // bool dynamic_smooth=PDeco.dynamic_smooth;
    // ScalarType devVal=MaxDevErr;
    // std::string pathN=ProjectName+"_setup_"+CurrentTimeStr+std::string(".txt");
    std::string pathN = folderProjectName + "/" + MeshName + "_setup.txt";
    // std::string pathN = MeshName + "_setup.txt";
    std::ofstream fout(pathN.c_str());
    if (!fout)
        return false;

    fout << "RUNNING:" << commandLine.c_str() << std::endl;
    fout << "Error THR:" << MaxErr << std::endl;
    fout << "Samples:" << RotSymmCond.NumSamples << std::endl;
    fout << "Contr Point:" << RotSymmCond.NuMControlP << std::endl;
    fout << "Only Non Quad:" << RotSymmCond.OnlyNonQuad << std::endl;
    fout << "Running Time:" << elapsed_time << std::endl;
    // NEW
    fout << "Symmetry:" << UseSymmetry << std::endl;
    fout << "Merge Dual Splits:" << RotSymmCond.GlobalDual << std::endl;
    fout << "Patches:" << NumPatchesRes << std::endl;
    fout << "Rotational Patches:" << NumRotPatchesRes << std::endl;
    fout << "Within Max Error:" << NumSolvedRes << std::endl;
    fout << "Max Fit Error:" << MaxFitErr << std::endl;
    fout << "Avg Fit Error:" << AvgFitErr << std::endl;
    // NEW: all the options of the run
    fout << "Mesh:" << PathMesh.c_str() << std::endl;
    fout << "Field File:" << (field_loaded ? PathField.c_str() : "none") << std::endl;
    fout << "Init By Curvature:" << Used_curv << std::endl;
    fout << "Ring:" << Nring << std::endl;
    fout << "Smooth Field:" << smooth_field << std::endl;
    fout << "Smoothness:" << GlobalSmoothVal << std::endl;
    {
        static const char *SplitNames[] = {"CC-ability", "Angle", "Equal Side",
                                           "Quadrangulation", "Pitagora", "Middle"};
        fout << "Dual Split:" << SplitNames[(int)RotSymmCond.SplitPolicy] << std::endl;
    }
    fout << "Min Sides:" << MinSides << std::endl;
    fout << "Max Sides:" << MaxSides << std::endl;
    fout << "Single Singularity:" << single_sing_cond << std::endl;
    fout << "Match Singularities:" << match_sing_cond << std::endl;
    fout << "Relax Paths:" << PDeco.relax_paths << std::endl;
    fout << "Split When Remove:" << PDeco.split_removal << std::endl;
    fout << "Dynamic Smooth:" << PDeco.dynamic_smooth << " steps " << PDeco.dynamics_smooth_steps << std::endl;
    fout << "Final Smooth:" << final_smooth << " passes " << final_smooth_passes << std::endl;
    fout << "Min Sing Distance:" << min_sing_distance << std::endl;
    fout << "Initial Sample:" << PathSampl.NumSamples << std::endl;
    fout << "Drift:" << drift_penalty << std::endl;
    fout << "Max Angle:" << maxAngle << std::endl;
    fout << "Diffuse Step:" << diffuse_step << std::endl;

    fout.close();
    return true;
}

// bool Used_curv = true;
// (declared above, used by the Batch Process)

void CreateOutputFolder()
{
    folderProjectName = ProjectName;

    std::ostringstream oss0;
    oss0 << std::fixed << std::setprecision(3) << MaxErr;
    std::string str0 = oss0.str();
    folderProjectName += "_D" + str0;

    // std::ostringstream oss1;
    // oss1 << std::fixed << "_" << RotSymmCond.NumSamples << "_" << RotSymmCond.NuMControlP;
    // std::string str1 = oss1.str();
    // folderProjectName += str1;
    if (!RotSymmCond.OnlyNonQuad)
        folderProjectName += "_Q";
    // (the even / ortho regularization is gone in the new library)
    // if (RotSymmCond.RType == Geo::DualPatch<ScalarType>::RTypeOrtho)
    //     folderProjectName += "_Ortho";
    // else
    //     folderProjectName += "_Even";

    if (Used_curv)
        folderProjectName += "_Curv";
    if (UseSymmetry)
        folderProjectName += "_Sym";

    try
    {
        // Check if the folder already exists
        if (!std::filesystem::exists(folderProjectName))
        {
            // Create the folder
            std::filesystem::create_directory(folderProjectName);
            std::cout << "Folder created successfully: " << folderProjectName << std::endl;
        }
        else
        {
            std::cout << "Folder already exists: " << folderProjectName << std::endl;
        }
    }
    catch (const std::exception &e)
    {
        std::cerr << "Error creating folder: " << e.what() << std::endl;
    }
}

// NEW: the rotational patches, one file per patch (with symmetry with its
// mirror)
void SaveRotPatches(const std::string &BasePath)
{
    std::vector<std::vector<Geo::Point3<ScalarType>>> RotVert;
    std::vector<std::vector<std::vector<int>>> RotFaces;
    RotSymmCond.GetAllPatches(RotVert, RotFaces, false,
                              mesh_is_half ? &SymmetryPlane : NULL);
    for (size_t i = 0; i < RotVert.size(); i++)
    {
        std::string FileName = BasePath + std::to_string(i) + "_rot.obj";
        std::cout << "Saving to:" << FileName.c_str() << std::endl;
        WriteOBJ(FileName.c_str(), RotVert[i], RotFaces[i]);
    }
}

// NEW: everything in the output folder (the command line batch and the Save
// All of the interface): setup, dual and rotational patches, layout (mesh,
// field, patches, submeshes; with symmetry the ones of the half and the
// whole mirrored mesh)
void SaveAllResults()
{
    if (!has_init_patches)
    {
        std::cout << "Nothing to save: run the Batch Process first" << std::endl;
        return;
    }
    CreateOutputFolder();
    SaveSetup();
    SaveDualPatches(folderProjectName);
    std::string Base = folderProjectName + "/" + MeshName;
    SaveRotPatches(Base);
    std::string Half = mesh_is_half ? "_half" : "";
    SaveMesh(Base);
    WriteField((Base + "_layout" + Half + ".ffield").c_str(), VertCurv, FaceCurv);
    PDeco.SavePatchesLayout(Base + "_layout" + Half + ".patch");
    PDeco.SaveSubMeshes(Base + "_submesh" + Half + ".obj");
    std::cout << "Saved in " << folderProjectName << std::endl;
}

int main(int argc, char *argv[])
{

    std::stringstream commandLineStr;
    for (int i = 0; i < argc; ++i)
    {
        commandLineStr << argv[i] << " ";
    }
    commandLine = commandLineStr.str();

    // oss<<"Initialized Log Window"<<std::endl;
    // AScene.SetOutputStream(&oss);

    assert(argc >= 2);
    if (argc < 2)
    {
        std::cout << "ERROR need mesh" << std::endl;
        exit(0);
    }

    // NEW: more candidate paths at the beginning
    PathSampl.NumSamples = 6000;
    // NEW: optimization of the paths at the end of the decomposition on,
    // split in the removal off
    PDeco.relax_paths = true;
    PDeco.split_removal = false;
    // NEW: the mesh smoothed around each added path (the paths smoothed at
    // the end); before off
    PDeco.dynamic_smooth = true;

    // NEW: the symmetry plane (as Tensostructures: x = 0)
    SymmetryPlane.Init(Geo::Point3<ScalarType>(0, 0, 0),
                       Geo::Point3<ScalarType>(1, 0, 0));

    PathMesh = std::string(argv[1]);
    LoadMesh(PathMesh);
    ProjectName = RemoveExtension(PathMesh);

    MeshName = GetFilanameNoExtension(PathMesh);

    if (argc > 2)
    {
        for (int i = 2; i < argc; i++)
        {
            if (std::string(argv[i]) == std::string("batch"))
            {
                do_batch = true;
                continue;
            }
            if ((GetFileExtension(std::string(argv[i])) == std::string("ffield")) ||
                (GetFileExtension(std::string(argv[i])) == std::string("field")))
            {
                PathField = std::string(argv[i]);
                std::cout << "Loading Field" << PathField.c_str() << std::endl;
                LoadField(PathField);
                std::cout << "DONE" << PathField.c_str() << std::endl;
                Used_curv = false;
                // NEW: the loaded field used (not from the curvature)
                field_loaded = has_cross_field;
                init_by_curvature = !field_loaded;
                if (!has_cross_field)
                {
                    std::cout << "ERROR LOADING FIELD" << std::endl;
                    exit(0);
                }
                continue;
            }

            if (std::string(argv[i]) == std::string("-rot_err"))
            {
                if ((i + 1) >= argc)
                    continue;
                float floatValue;
                try
                {
                    // Convert the command-line argument to a float
                    floatValue = std::stof(argv[i + 1]);
                    // Use the float value as needed
                }
                catch (const std::invalid_argument &e)
                {
                    std::cerr << "Invalid argument: " << e.what() << std::endl;
                    continue;
                }
                catch (const std::out_of_range &e)
                {
                    std::cerr << "Out of range error: " << e.what() << std::endl;
                    continue;
                }
                MaxErr = floatValue;
                RotSymmCond.MaxErr = (ScalarType)MaxErr * MeshBox.Diag();
            }
            if (std::string(argv[i]) == std::string("-numsampl"))
            {
                if ((i + 1) >= argc)
                    continue;
                try
                {
                    // Convert the command-line argument to a int
                    RotSymmCond.NumSamples = std::stoi(argv[i + 1]);
                    // Use the float value as needed
                }
                catch (const std::invalid_argument &e)
                {
                    std::cerr << "Invalid argument: " << e.what() << std::endl;
                    continue;
                }
                catch (const std::out_of_range &e)
                {
                    std::cerr << "Out of range error: " << e.what() << std::endl;
                    continue;
                }
            }
            if (std::string(argv[i]) == std::string("-numcontrol"))
            {
                if ((i + 1) >= argc)
                    continue;
                try
                {
                    // Convert the command-line argument to a float
                    RotSymmCond.NuMControlP = std::stof(argv[i + 1]);
                    // Use the float value as needed
                }
                catch (const std::invalid_argument &e)
                {
                    std::cerr << "Invalid argument: " << e.what() << std::endl;
                    continue;
                }
                catch (const std::out_of_range &e)
                {
                    std::cerr << "Out of range error: " << e.what() << std::endl;
                    continue;
                }
            }
            if (std::string(argv[i]) == std::string("-only_non_quad"))
            {
                RotSymmCond.OnlyNonQuad = true;
            }
            if (std::string(argv[i]) == std::string("-ortho"))
            {
                // RotSymmCond.RType = Geo::DualPatch<ScalarType>::RTypeOrtho;
                std::cout << "-ortho: no more used (no regularization type in the new library)" << std::endl;
            }
            // NEW
            if (std::string(argv[i]) == std::string("-symmetry"))
                UseSymmetry = true;
            if (std::string(argv[i]) == std::string("-local_dual"))
                RotSymmCond.GlobalDual = false;
            if (std::string(argv[i]) == std::string("-verbose"))
                RotSymmCond.writeDebug = true;
            // NEW: -dual_split cc|angle|equal|quad|pita
            if ((std::string(argv[i]) == std::string("-dual_split")) && (i + 1 < argc))
            {
                std::string M(argv[i + 1]);
                if (M == "cc") RotSymmCond.SplitPolicy = RotSymmetryCondition<ScalarType>::DS_CCAbility;
                if (M == "angle") RotSymmCond.SplitPolicy = RotSymmetryCondition<ScalarType>::DS_Angle;
                if (M == "equal") RotSymmCond.SplitPolicy = RotSymmetryCondition<ScalarType>::DS_EqualSide;
                if (M == "quad") RotSymmCond.SplitPolicy = RotSymmetryCondition<ScalarType>::DS_Quadrangulation;
                if (M == "pita") RotSymmCond.SplitPolicy = RotSymmetryCondition<ScalarType>::DS_Pitagora;
                if (M == "middle") RotSymmCond.SplitPolicy = RotSymmetryCondition<ScalarType>::DS_Middle;
            }
            // (the merged dual is always the condition)
            // if (std::string(argv[i]) == std::string("-merge_at_end"))
            //     RotSymmCond.GlobalCheck = false;
        }
    }

    if (do_batch)
    {
        // CreateOutputFolder();
        // (after the Batch Process: the name of the folder says how the
        // field was made)

        auto t0 = std::chrono::high_resolution_clock::now();
        BatchProcess();
        auto t1 = std::chrono::high_resolution_clock::now();
        auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(t1 - t0);
        elapsed_time = duration.count();
        // SaveSetup();
        // SaveDualPatches(folderProjectName);
        // NEW: everything, as the Save All of the interface
        SaveAllResults();
        exit(0);
    }

    // if (argc == 3)
    // {
    //     PathField = std::string(argv[2]);
    //     LoadField(PathField);
    // }

    InitGLFW_Window();

    InitIMGui();

    trackball.center = Geo::Point3<float>(0, 0, 0);
    trackball.radius = 1;

    glewInit();
    // Main loop
    while (!glfwWindowShouldClose(window))
    {
        glfwPollEvents();

        // Start the Dear ImGui frame
        ImGui_ImplOpenGL2_NewFrame();
        ImGui_ImplGlfw_NewFrame();
        ImGui::NewFrame();
        // ImGui::SetNextWindowPos(ImVec2(20, 20));
        // NEW: initial positions (only the first time, then imgui.ini keeps
        // them): Tools top left, Render top right, Export bottom left
        ImGui::SetNextWindowPos(ImVec2(10, 10), ImGuiCond_FirstUseEver);
        // SetDecomposeBar();
        SetToolsBar();
        int windowWidth, windowHeight;
        glfwGetWindowSize(window, &windowWidth, &windowHeight);
        // ImGui::SetNextWindowPos(ImVec2(windowWidth-200, 20));
        ImGui::SetNextWindowPos(ImVec2((float)windowWidth - 260, 10), ImGuiCond_FirstUseEver);
        SetRenderBar();
        // ImGui::Render();
        ImGui::SetNextWindowPos(ImVec2((float)windowWidth - 300, 340), ImGuiCond_FirstUseEver);
        SetConditionsBar();

        glfwGetWindowSize(window, &windowWidth, &windowHeight);
        // ImGui::SetNextWindowPos(ImVec2(windowWidth-400, windowHeight-200));
        // ImGui::SetNextWindowPos(ImVec2(10, (float)windowHeight - 190), ImGuiCond_FirstUseEver);
        // SetExportBar();
        // (the save in the Tools window, the smoothing removed)

        // SetFieldBar();
        // (the field is in the Tools window)

        ImGui::Render();

        GLDrawMesh();

        // If you are using this code with non-legacy OpenGL header/contexts (which you should not, prefer using imgui_impl_opengl3.cpp!!),
        // you may need to backup/reset/restore other state, e.g. for current shader using the commented lines below.
        ImGui_ImplOpenGL2_RenderDrawData(ImGui::GetDrawData());

        glfwMakeContextCurrent(window);
        glfwSwapBuffers(window);
    }

    // Cleanup
    ImGui_ImplOpenGL2_Shutdown();
    ImGui_ImplGlfw_Shutdown();
    ImGui::DestroyContext();

    glfwDestroyWindow(window);
    glfwTerminate();

    return 0;
}
