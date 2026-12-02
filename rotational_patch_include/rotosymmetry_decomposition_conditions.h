#ifndef ROTOSYMMETRY_DECOMPOSITION_CONDITION
#define ROTOSYMMETRY_DECOMPOSITION_CONDITION

#include <atomic>
#include <chrono>
#include <map>
#include <iostream>
#include <thread>
#include <vector>
#include <field_graph/patch_managing.h>
#include <field_graph/dual_patches.h>
#include <field_graph/basic_decomposition_conditions.h>
#include <field_graph/dual_definitions.h>
#include <mesh_functions.h>
#include <plane3.h>
#include <Space_Query/triangle_grid_3D.h>
#include <UV_param.h>
#include <point2.h>
#include <point3.h>
#include "rotosymmetry_error.h"

template <class ScalarType>
struct RotSymmetryPatchData
{
    Geo::Box3<ScalarType> BBox;
    std::vector<Geo::Point3<ScalarType>> DualPos3D;
    std::vector<std::vector<int>> DualFaces;
    std::vector<std::vector<int>> DualNextF;
    std::vector<std::vector<int>> DualNextE;
    std::vector<Geo::Point3<ScalarType>> DualFaceNorm;
    std::vector<Geo::Point3<ScalarType>> DualVertNorm;

    std::vector<Geo::Point3<ScalarType>> RotSymmPos3D;
    std::vector<std::vector<int>> RotSymmFaces;
    std::vector<std::vector<int>> RotSymmNextF;
    std::vector<std::vector<int>> RotSymmNextE;

    std::vector<Geo::Point3<ScalarType>> RotSymmFaceNorm;
    std::vector<Geo::Point3<ScalarType>> RotSymmVertNorm;
    ScalarType Error;
    Geo::Point3<ScalarType> AnchorP;
    Geo::Point3<ScalarType> AxisVector;
    Geo::Point3<ScalarType> maxminEigenValues;
    
    void Clear()
    {
        BBox.SetEmpty();
        DualPos3D.clear();
        DualFaces.clear();
        DualNextF.clear();
        DualNextE.clear();
        DualFaceNorm.clear();
        DualVertNorm.clear();

        RotSymmPos3D.clear();
        RotSymmFaces.clear();
        RotSymmFaceNorm.clear();
        RotSymmVertNorm.clear();
        Error = 0;
        AnchorP = Geo::Point3<ScalarType>(0, 0, 0);
        AxisVector = Geo::Point3<ScalarType>(0, 0, 0);
        maxminEigenValues = Geo::Point3<ScalarType>(0, 0, 0);
    }

    void UpdateNormalBox()
    {

        if (RotSymmFaces.size() > 0)
        {
            Geo::ComputeNormals(RotSymmPos3D, RotSymmFaces,
                                RotSymmFaceNorm, RotSymmVertNorm);
            BBox.Init(RotSymmPos3D);
            Geo::getFFAdjacency(RotSymmFaces, RotSymmNextF, RotSymmNextE);
        }

        if (DualFaces.size() > 0)
        {
            Geo::ComputeNormals(DualPos3D, DualFaces,
                                DualFaceNorm, DualVertNorm);
            Geo::getFFAdjacency(DualFaces, DualNextF, DualNextE);
        }
    }
};

template <class ScalarType>
struct RotSymmetryCondidionData
{
    std::vector<RotSymmetryPatchData<ScalarType>> SymmPData;
    // bool Dualizable;

    void Clear()
    {
        SymmPData.clear();
    }

    void Clear(const int IndexPatch)
    {
        assert(IndexPatch >= 0);
        assert(IndexPatch < SymmPData.size());
        SymmPData[IndexPatch].Clear();
    }

    void UpdateNormalBox(const int IndexPatch)
    {
        assert(IndexPatch >= 0);
        assert(IndexPatch < SymmPData.size());
        SymmPData[IndexPatch].UpdateNormalBox();
    }

    void AllocateNew()
    {
        SymmPData.resize(SymmPData.size() + 1);
    }

    void AllocateTo(const int IndexPatch)
    {
        SymmPData.resize(IndexPatch + 1);
    }

    void UpdatePatchIndex(std::map<int, int> &PatchIdxRemap)
    {
        std::vector<RotSymmetryPatchData<ScalarType>> NewSymmPData;
        // std::vector<bool> NewDualizable;

        for (int i = 0; i < SymmPData.size(); i++)
        {
            int OldPatchIDx = i;

            // if no index, was an empty patcj
            if (PatchIdxRemap.count(OldPatchIDx) == 0)
                continue;

            int NewPatchIDx = PatchIdxRemap[OldPatchIDx];

            // allocate if needed
            if (NewSymmPData.size() < (NewPatchIDx + 1))
            {
                NewSymmPData.resize(NewPatchIDx + 1);
                // NewDualizable.resize(NewPatchIDx + 1);
            }

            NewSymmPData[NewPatchIDx] = SymmPData[OldPatchIDx];
            // NewDualizable[NewPatchIDx] = Dualizable[OldPatchIDx];
        }
        SymmPData = NewSymmPData;
    }

    RotSymmetryCondidionData()
    {
        // Dualizable = false;
    }
};

template <class ScalarType>
class RotSymmetryCondition : public Geo::PatchCondition<ScalarType>
{

public:
    bool OnlyNonQuad;
    ScalarType MaxErr;
    RotSymmetryCondidionData<ScalarType> RotData,RotDataOld;
    std::vector<Geo::Point3<ScalarType>> &InputPos3D;
    std::vector<std::vector<int>> &InputFaces;

    int NumSamples;
    int NuMControlP;
    
    bool writeDebug;
    // NEW: the pieces of a patch fitted in parallel (default true)
    bool ParallelFit;
    // NEW: how the dual splits the patches (DualVertexPlacement): the split
    // edges from the Catmull-Clark ratios (the library default), or split
    // edges and central vertex that make the quads as regular as possible
    // for one of the energies (split edges starting from the middle of the
    // sides)
    enum DualSplitPolicy
    {
        DS_CCAbility,
        DS_Angle,
        DS_EqualSide,
        DS_Quadrangulation,
        DS_Pitagora,
        DS_Middle
    };
    DualSplitPolicy SplitPolicy;

    void SetDualPolicy(typename Geo::DualPatch<ScalarType>::DualParameter &DualParam) const
    {
        typedef Geo::DualVertexPlacement<ScalarType> DVP;
        if (SplitPolicy == DS_CCAbility)
            return; // (the default of the library)
        DualParam.InitSplitMode = DVP::IET_Middle;
        typename DVP::EnergyMode E = DVP::EM_Angle;
        if (SplitPolicy == DS_EqualSide)
            E = DVP::EM_EqualSide;
        if (SplitPolicy == DS_Quadrangulation)
            E = DVP::EM_Quadrangulation;
        if (SplitPolicy == DS_Pitagora)
            E = DVP::EM_Pitagora;
        DualParam.SideEnergy = E;
        DualParam.CenterEnergy = E;
        // middle: the split edges at the middle of the sides (by length),
        // the central vertex by the angles
        if (SplitPolicy == DS_Middle)
            DualParam.FixSplitEdges = true;
    }

    // NEW: patches with more corners get no dual (before fixed to 5; at most
    // 6, the largest valence of the dual)
    int MaxCorners;

    // NEW: the dual of all the patches together (UpdateGlobalData), with the
    // split edge of a side shared by two patches merged
    // (DualParameter::SnapSides), so that the dual has as few T-junctions as
    // possible; the patches are checked again on it
    // (IsCorrectAfterGlobalData) and it is the one drawn and saved. The local
    // dual (UpdatePatchData, one patch alone) is only the first check.
    // Default true
    bool GlobalDual;
    // with GlobalDual: the merged dual also during the decomposition (the
    // patches checked on it, slower); false: merged only at the end
    // (ReupdateAll), the decomposition checks the dual of each patch alone.
    // Default true
    bool GlobalCheck;
    // largest move of a split edge to merge it with the one of the other
    // patch, fraction of the side (large: always merged)
    ScalarType SideSnapRatio;
    RotSymmetryCondidionData<ScalarType> GlobalRotData, GlobalRotDataOld;
    bool has_global_data, has_global_data_old;

    // NEW: the fits already done (key: positions and faces of the piece), so
    // that a piece of the dual that did not change is not fitted again (the
    // global dual is recomputed at each step, most of its pieces are the
    // same)
    struct FitResult
    {
        std::vector<Geo::Point3<ScalarType>> SymmPos;
        std::vector<std::vector<int>> SymmFaces;
        Geo::Point3<ScalarType> Anchor;
        Geo::Point3<ScalarType> Axis;
        ScalarType Err;
    };
    std::map<std::vector<ScalarType>, FitResult> FitCache;
    size_t MaxCacheSize;
    // pieces fitted / taken from the cache since the last summary
    size_t LastFitted = 0, LastCached = 0;
    // OLD (the even / ortho regularization of the old dual extraction: the
    // new Geo::DualPatch places the dual vertices with DualVertexPlacement,
    // the parameter is gone)
    // typename Geo::DualPatch<ScalarType>::RegType RType;

    // NEW: the decomposer saves / restores the fitted patches when a removed
    // path is rejected, instead of fitting again the restored patches (the
    // base class says false, so SaveStatus / RestoreStatus were never called)
    virtual bool NeedSaveStatus() const override { return true; }

     virtual void SaveStatus()override
    {
         RotDataOld=RotData;
         GlobalRotDataOld = GlobalRotData;
         has_global_data_old = has_global_data;
        // SolvedPos3DOld=SolvedPos3D;
        // FacesOld=Faces;
    }

    virtual void RestoreStatus()override
    {
        RotData=RotDataOld;
        GlobalRotData = GlobalRotDataOld;
        has_global_data = has_global_data_old;
        // DData=DDataOld;
        // SolvedPos3D=SolvedPos3DOld;
        // Faces=FacesOld;
    }

    virtual void UpdatePatchIndex(std::map<int, int> &PatchIdxRemap) override
    {
        RotData.UpdatePatchIndex(PatchIdxRemap);
        GlobalRotData.UpdatePatchIndex(PatchIdxRemap);
    }

    // NEW: the data drawn and saved: the global dual if computed
    const RotSymmetryCondidionData<ScalarType> &OutputData() const
    {
        if (GlobalDual && has_global_data)
            return GlobalRotData;
        return RotData;
    }

    // NEW: all the data cleared (before a new decomposition)
    void ClearAll()
    {
        RotData.Clear();
        RotDataOld.Clear();
        GlobalRotData.Clear();
        GlobalRotDataOld.Clear();
        has_global_data = false;
        has_global_data_old = false;
    }

    // OLD
    // void GetAllDualPatches(std::vector<std::vector<Geo::Point3<ScalarType>>> &DualPatchVert,
    //                         std::vector<std::vector<std::vector<int>>> &DualPatchFaces)
    // {
    //     DualPatchFaces.clear();
    //     DualPatchFaces.clear();
    //     for (size_t i = 0; i < RotData.SymmPData.size(); i++)
    //     {
    //         std::vector<std::vector<Geo::Point3<ScalarType>>> PatchSubMeshesV;
    //         std::vector<std::vector<std::vector<int>>> PatchSubMeshesF;
    //         std::vector<std::vector<int>> OriginalV, OriginalF;
    //         SplitByFFConnectedComponenent(RotData.SymmPData[i].DualPos3D,
    //                                       RotData.SymmPData[i].DualFaces,
    //                                       PatchSubMeshesV, PatchSubMeshesF,
    //                                       OriginalV, OriginalF);
    //         DualPatchVert.insert(DualPatchVert.end(), PatchSubMeshesV.begin(), PatchSubMeshesV.end());
    //         DualPatchFaces.insert(DualPatchFaces.end(), PatchSubMeshesF.begin(), PatchSubMeshesF.end());
    //     }
    // }

    // NEW: the connected components of a mesh; with MirrorPlane (layout
    // computed on the half of a symmetric mesh) the mesh is mirrored first,
    // so a piece touching the plane is joined with its mirror into one piece
    static void GetPieces(const std::vector<Geo::Point3<ScalarType>> &Pos,
                          const std::vector<std::vector<int>> &Faces,
                          const Geo::Plane3<ScalarType> *MirrorPlane,
                          std::vector<std::vector<Geo::Point3<ScalarType>>> &PiecesV,
                          std::vector<std::vector<std::vector<int>>> &PiecesF)
    {
        PiecesV.clear();
        PiecesF.clear();
        if (Faces.size() == 0)
            return;
        std::vector<std::vector<int>> OriginalV, OriginalF;
        SplitByFFConnectedComponenent(Pos, Faces, PiecesV, PiecesF,
                                      OriginalV, OriginalF);
        if (MirrorPlane == NULL)
            return;
        // each piece with its own mirror (mirroring the whole mesh would
        // also join the pieces sharing a side)
        std::vector<std::vector<Geo::Point3<ScalarType>>> HalfV = PiecesV;
        std::vector<std::vector<std::vector<int>>> HalfF = PiecesF;
        PiecesV.clear();
        PiecesF.clear();
        for (size_t i = 0; i < HalfV.size(); i++)
        {
            std::set<int> MiddleV;
            MirrorMesh<ScalarType>(HalfV[i], HalfF[i], *MirrorPlane, MiddleV);
            RemoveDuplicatedVert(HalfV[i], HalfF[i]);
            std::vector<std::vector<Geo::Point3<ScalarType>>> CurrV;
            std::vector<std::vector<std::vector<int>>> CurrF;
            SplitByFFConnectedComponenent(HalfV[i], HalfF[i], CurrV, CurrF,
                                          OriginalV, OriginalF);
            PiecesV.insert(PiecesV.end(), CurrV.begin(), CurrV.end());
            PiecesF.insert(PiecesF.end(), CurrF.begin(), CurrF.end());
        }
    }

    // NEW: the dual patches (DualPatches true, one mesh per piece) or the
    // fitted rotational patches (false, one mesh per patch); DualPatchVert
    // was not cleared
    void GetAllPatches(std::vector<std::vector<Geo::Point3<ScalarType>>> &PatchVert,
                       std::vector<std::vector<std::vector<int>>> &PatchFaces,
                       bool DualPatches = true,
                       const Geo::Plane3<ScalarType> *MirrorPlane = NULL)
    {
        PatchVert.clear();
        PatchFaces.clear();
        const RotSymmetryCondidionData<ScalarType> &RotData = OutputData();
        for (size_t i = 0; i < RotData.SymmPData.size(); i++)
        {
            std::vector<std::vector<Geo::Point3<ScalarType>>> PatchSubMeshesV;
            std::vector<std::vector<std::vector<int>>> PatchSubMeshesF;
            if (DualPatches)
                GetPieces(RotData.SymmPData[i].DualPos3D,
                          RotData.SymmPData[i].DualFaces, MirrorPlane,
                          PatchSubMeshesV, PatchSubMeshesF);
            else
            {
                // the fitted surfaces: one mesh per patch (with its mirror),
                // not split in connected components (a fitted surface can be
                // made of several pieces)
                if (RotData.SymmPData[i].RotSymmFaces.size() == 0)
                    continue;
                PatchSubMeshesV.push_back(RotData.SymmPData[i].RotSymmPos3D);
                PatchSubMeshesF.push_back(RotData.SymmPData[i].RotSymmFaces);
                if (MirrorPlane != NULL)
                {
                    std::set<int> MiddleV;
                    MirrorMesh<ScalarType>(PatchSubMeshesV[0], PatchSubMeshesF[0],
                                           *MirrorPlane, MiddleV, false);
                }
            }
            PatchVert.insert(PatchVert.end(), PatchSubMeshesV.begin(), PatchSubMeshesV.end());
            PatchFaces.insert(PatchFaces.end(), PatchSubMeshesF.begin(), PatchSubMeshesF.end());
        }
    }

    void GetAllDualPatches(std::vector<std::vector<Geo::Point3<ScalarType>>> &DualPatchVert,
                           std::vector<std::vector<std::vector<int>>> &DualPatchFaces,
                           const Geo::Plane3<ScalarType> *MirrorPlane = NULL)
    {
        GetAllPatches(DualPatchVert, DualPatchFaces, true, MirrorPlane);
    }

    // NEW: error of the fit of each non empty patch (-1: no rotational patch,
    // e.g. more than 5 corners or not dualizable)
    void GetPatchErrors(const Geo::PatchManaging<ScalarType> &PatchM,
                        std::vector<ScalarType> &PatchErr) const
    {
        PatchErr.clear();
        const RotSymmetryCondidionData<ScalarType> &RotData = OutputData();
        for (size_t i = 0; i < PatchM.NumPatches(); i++)
        {
            if (PatchM.isEmpty(i))
                continue;
            if ((i >= RotData.SymmPData.size()) ||
                (RotData.SymmPData[i].DualFaces.size() == 0))
            {
                PatchErr.push_back(-1);
                continue;
            }
            PatchErr.push_back(RotData.SymmPData[i].Error);
        }
    }

    // NEW: the key of a piece in the cache (fit parameters, positions,
    // faces)
    std::vector<ScalarType> PieceKey(const std::vector<Geo::Point3<ScalarType>> &V,
                                     const std::vector<std::vector<int>> &F) const
    {
        std::vector<ScalarType> Key;
        Key.reserve(3 + V.size() * 3 + F.size() * 3);
        Key.push_back(NumSamples);
        Key.push_back(NuMControlP);
        Key.push_back(V.size());
        for (size_t i = 0; i < V.size(); i++)
        {
            Key.push_back(V[i].X);
            Key.push_back(V[i].Y);
            Key.push_back(V[i].Z);
        }
        for (size_t i = 0; i < F.size(); i++)
            for (size_t j = 0; j < F[i].size(); j++)
                Key.push_back(F[i][j]);
        return Key;
    }

    // NEW: fit of the pieces (the quads of a dual), in parallel, the ones in
    // the cache not fitted again
    void FitAll(const std::vector<std::vector<Geo::Point3<ScalarType>>> &SubMeshesV,
                const std::vector<std::vector<std::vector<int>>> &SubMeshesF,
                std::vector<FitResult> &Res)
    {
        RotFitVerbose = writeDebug;
        size_t NumPieces = SubMeshesV.size();
        Res.clear();
        Res.resize(NumPieces);
        std::vector<std::vector<ScalarType>> Keys(NumPieces);
        std::vector<size_t> ToFit;
        for (size_t i = 0; i < NumPieces; i++)
        {
            Keys[i] = PieceKey(SubMeshesV[i], SubMeshesF[i]);
            auto It = FitCache.find(Keys[i]);
            if (It != FitCache.end())
                Res[i] = It->second;
            else
                ToFit.push_back(i);
        }
        auto FitPiece = [&](size_t i)
        {
            if (writeDebug)
                std::cout << "Computing PATCHES" << std::endl;
            Res[i].Err = 0;
            MeshToRotPatch(SubMeshesV[i], SubMeshesF[i], Res[i].Anchor, Res[i].Axis,
                           Res[i].Err, Res[i].SymmPos, Res[i].SymmFaces,
                           NuMControlP, NumSamples);
        };
        size_t NumThreads = std::max((unsigned int)1, std::thread::hardware_concurrency());
        if ((!ParallelFit) || (ToFit.size() < 2) || (NumThreads < 2))
        {
            for (size_t k = 0; k < ToFit.size(); k++)
                FitPiece(ToFit[k]);
        }
        else
        {
            std::atomic<size_t> Next(0);
            std::vector<std::thread> Threads;
            for (size_t t = 0; t < std::min(NumThreads, ToFit.size()); t++)
                Threads.emplace_back([&]()
                {
                    for (size_t k = Next++; k < ToFit.size(); k = Next++)
                        FitPiece(ToFit[k]);
                });
            for (size_t t = 0; t < Threads.size(); t++)
                Threads[t].join();
        }
        LastFitted += ToFit.size();
        LastCached += NumPieces - ToFit.size();
        if (FitCache.size() + ToFit.size() > MaxCacheSize)
            FitCache.clear();
        for (size_t k = 0; k < ToFit.size(); k++)
            FitCache[Keys[ToFit[k]]] = Res[ToFit[k]];
    }

    // NEW: the fitted pieces appended to the data of a patch (error: the
    // largest RMS distance; axis: the one of the last piece, as before)
    void AppendFits(const std::vector<FitResult> &Res,
                    RotSymmetryPatchData<ScalarType> &PD) const
    {
        ScalarType MaxE = 0;
        for (size_t i = 0; i < Res.size(); i++)
        {
            MaxE = std::max(MaxE, sqrt(Res[i].Err));
            AppendMesh(PD.RotSymmPos3D, PD.RotSymmFaces, Res[i].SymmPos,
                       Res[i].SymmFaces);
            PD.AnchorP = Res[i].Anchor;
            PD.AxisVector = Res[i].Axis;
        }
        PD.Error = MaxE;
    }

    void FitPieces(const std::vector<std::vector<Geo::Point3<ScalarType>>> &SubMeshesV,
                   const std::vector<std::vector<std::vector<int>>> &SubMeshesF,
                   RotSymmetryPatchData<ScalarType> &PD)
    {
        std::vector<FitResult> Res;
        FitAll(SubMeshesV, SubMeshesF, Res);
        AppendFits(Res, PD);
    }

    // NEW: the patches that get a dual (as UpdatePatchData: at most 5
    // corners, not glued to itself)
    bool Dualizable(const Geo::PatchManaging<ScalarType> &PatchM,
                    const int IndexPatch) const
    {
        if (PatchM.isEmpty(IndexPatch))
            return false;
        if (PatchM.NumCorners(IndexPatch) > MaxCorners)
            return false;
        std::vector<int> Istances;
        PosInstances<ScalarType>(PatchM.PData.SubPatchVertPos[IndexPatch], Istances);
        for (size_t i = 0; i < Istances.size(); i++)
            if (Istances[i] > 1)
                return false;
        return true;
    }

    // NEW: the dual of all the patches together, the split edges shared by
    // two patches merged, then the fit of its pieces (GlobalRotData)
    void ComputeGlobalDual(const Geo::PatchManaging<ScalarType> &PatchM)
    {
        auto t0 = std::chrono::high_resolution_clock::now();
        LastFitted = 0;
        LastCached = 0;
        ComputeGlobalDualData(PatchM);
        auto t1 = std::chrono::high_resolution_clock::now();
        PrintSummary(PatchM, GlobalRotData,
                     std::chrono::duration<double>(t1 - t0).count());
    }

    // NEW: one line per solve: patches, the ones with a rotational patch and
    // within the max error, pieces fitted / from the cache, largest error
    // (fraction of MaxErr), time
    void PrintSummary(const Geo::PatchManaging<ScalarType> &PatchM,
                      const RotSymmetryCondidionData<ScalarType> &Data,
                      double Seconds) const
    {
        int NumP = 0, NumRot = 0, NumOk = 0;
        ScalarType MaxE = 0;
        for (size_t i = 0; i < PatchM.NumPatches(); i++)
        {
            if (PatchM.isEmpty(i))
                continue;
            NumP++;
            if ((i < Data.SymmPData.size()) && (Data.SymmPData[i].DualFaces.size() > 0))
            {
                NumRot++;
                MaxE = std::max(MaxE, Data.SymmPData[i].Error);
            }
            if (CheckData(Data, i))
                NumOk++;
        }
        std::cout << "[RotFit] patches " << NumP << ", rotational " << NumRot
                  << ", within the error " << NumOk << " | pieces fitted "
                  << LastFitted << ", cached " << LastCached;
        if (MaxErr > 0)
            std::cout << " | max error " << MaxE / MaxErr << " of the threshold";
        std::cout << " | " << Seconds << " s" << std::endl;
    }

    void ComputeGlobalDualData(const Geo::PatchManaging<ScalarType> &PatchM)
    {
        GlobalRotData.Clear();
        has_global_data = true;
        if (PatchM.NumPatches() == 0)
            return;
        GlobalRotData.AllocateTo(PatchM.NumPatches() - 1);

        // the patches that get a dual
        Geo::PrimalPatchData<ScalarType> PData;
        std::vector<int> PatchIdx;
        for (size_t i = 0; i < PatchM.NumPatches(); i++)
        {
            if (!Dualizable(PatchM, i))
                continue;
            PatchIdx.push_back(i);
            PData.PatchFaces.push_back(PatchM.PData.SubPatchFaces[i]);
            PData.PatchVertPos.push_back(PatchM.PData.SubPatchVertPos[i]);
            PData.PatchCorners.push_back(PatchM.PData.PatchCorners[i]);
            PData.EdgePatchSides.push_back(PatchM.PData.EdgePatchSides[i]);
            std::vector<int> PatchSing;
            PatchM.PatchSingularities(i, PatchSing);
            PData.PatchSingularities.push_back(PatchSing);
        }
        if (PatchIdx.empty())
            return;

        // all the patches in one mesh (to find the patch of each piece)
        std::vector<Geo::Point3<ScalarType>> AllPos;
        std::vector<std::vector<int>> AllFaces;
        std::vector<int> AllFacePatch;
        for (size_t k = 0; k < PatchIdx.size(); k++)
        {
            AppendMesh(AllPos, AllFaces, PData.PatchVertPos[k], PData.PatchFaces[k]);
            AllFacePatch.resize(AllFaces.size(), PatchIdx[k]);
        }

        typename Geo::DualPatch<ScalarType>::DualParameter DualParam;
        DualParam.OnlyNonQuad = OnlyNonQuad;
        // NEW: the largest valence of the dual as the limit of the corners
        DualParam.MaxValence = std::max(MaxCorners, 3);
        SetDualPolicy(DualParam);
        DualParam.SnapSides = true;
        DualParam.SideSnapRatio = SideSnapRatio;

        std::vector<Geo::Point3<ScalarType>> DualPos;
        std::vector<std::vector<int>> DualFaces;
        std::vector<std::vector<int>> PerPieceFaceIDX;
        std::vector<std::vector<int>> PerPieceCornerIDX;
        Geo::DualPatch<ScalarType>::ExtractDual(PData, DualParam, DualPos, DualFaces,
                                                PerPieceFaceIDX, PerPieceCornerIDX,
                                                false, writeDebug, writeDebug);
        if (DualFaces.empty())
            return;

        Geo::TriangleSpatialIndex<ScalarType> Grid;
        Grid.Init(AllPos, AllFaces);
        Geo::Box3<ScalarType> BB;
        BB.Init(AllPos);

        // each piece as a mesh, with its patch (the one closest to the
        // barycenter of its largest face)
        std::vector<std::vector<Geo::Point3<ScalarType>>> PiecesV;
        std::vector<std::vector<std::vector<int>>> PiecesF;
        std::vector<int> PiecePatch;
        for (size_t p = 0; p < PerPieceFaceIDX.size(); p++)
        {
            if (PerPieceFaceIDX[p].empty())
                continue;
            std::vector<Geo::Point3<ScalarType>> PV;
            std::vector<std::vector<int>> PF;
            std::map<int, int> VMap;
            ScalarType BestA = -1;
            Geo::Point3<ScalarType> BestBary;
            for (size_t j = 0; j < PerPieceFaceIDX[p].size(); j++)
            {
                const std::vector<int> &F = DualFaces[PerPieceFaceIDX[p][j]];
                std::vector<int> NewF;
                for (size_t k = 0; k < F.size(); k++)
                {
                    if (VMap.count(F[k]) == 0)
                    {
                        VMap[F[k]] = PV.size();
                        PV.push_back(DualPos[F[k]]);
                    }
                    NewF.push_back(VMap[F[k]]);
                }
                PF.push_back(NewF);
                Geo::Point3<ScalarType> P0 = DualPos[F[0]];
                Geo::Point3<ScalarType> P1 = DualPos[F[1]];
                Geo::Point3<ScalarType> P2 = DualPos[F[2]];
                ScalarType A = Geo::Cross(P1 - P0, P2 - P0).Norm();
                if (A > BestA)
                {
                    BestA = A;
                    BestBary = (P0 + P1 + P2) / 3;
                }
            }
            int ClosestF = -1;
            Geo::Point3<ScalarType> ClosestP;
            Grid.GridClosest(AllPos, AllFaces, BestBary, BB.Diag(), ClosestF, ClosestP);
            if (ClosestF < 0)
                continue;
            PiecesV.push_back(PV);
            PiecesF.push_back(PF);
            PiecePatch.push_back(AllFacePatch[ClosestF]);
        }

        std::vector<FitResult> Res;
        FitAll(PiecesV, PiecesF, Res);

        // per patch: its pieces (in the order of the dual) and their fits
        for (size_t k = 0; k < PatchIdx.size(); k++)
        {
            int IndexP = PatchIdx[k];
            std::vector<FitResult> PatchRes;
            RotSymmetryPatchData<ScalarType> &PD = GlobalRotData.SymmPData[IndexP];
            for (size_t p = 0; p < PiecesV.size(); p++)
            {
                if (PiecePatch[p] != IndexP)
                    continue;
                AppendMesh(PD.DualPos3D, PD.DualFaces, PiecesV[p], PiecesF[p]);
                PatchRes.push_back(Res[p]);
            }
            AppendFits(PatchRes, PD);
            GlobalRotData.UpdateNormalBox(IndexP);
        }
    }

    // NEW: the check of a patch on some data (as IsCorrect)
    bool CheckData(const RotSymmetryCondidionData<ScalarType> &Data,
                   const int &IndexPatch) const
    {
        if (IndexPatch >= (int)Data.SymmPData.size())
            return false;
        if (Data.SymmPData[IndexPatch].DualFaces.size() == 0)
            return false;
        if (MaxErr <= 0)
            return true;
        return (Data.SymmPData[IndexPatch].Error <= MaxErr);
    }

    // NEW: the patch on the global dual (merged split edges)
    bool IsCorrectAfterGlobalData(const Geo::PatchManaging<ScalarType> &PatchM,
                                  const int &IndexPatch) const override
    {
        (void)PatchM;
        if ((!GlobalDual) || (!GlobalCheck))
            return true;
        // (no global data yet: the local check decides)
        if (!has_global_data)
            return true;
        return CheckData(GlobalRotData, IndexPatch);
    }

    // NEW: solved patch (local and, if used, global check)
    bool IsSolved(const Geo::PatchManaging<ScalarType> &PatchM,
                  const int &IndexPatch) const
    {
        if (GlobalDual && has_global_data)
            return CheckData(GlobalRotData, IndexPatch);
        return IsCorrect(PatchM, IndexPatch);
    }

    void UpdateRotSymmFromDual(const int &IndexPatch)
    {
        RotData.SymmPData[IndexPatch].RotSymmPos3D.clear();
        RotData.SymmPData[IndexPatch].RotSymmFaces.clear();
        
        if (RotData.SymmPData[IndexPatch].DualFaces.size() == 0)
            return;

        // get the different patches
        std::vector<std::vector<Geo::Point3<ScalarType>>> SubMeshesV;
        std::vector<std::vector<std::vector<int>>> SubMeshesF;
        std::vector<std::vector<int>> OriginalV, OriginalF;
        //WriteOBJ("Test0.obj",RotData.SymmPData[IndexPatch].DualPos3D,RotData.SymmPData[IndexPatch].DualFaces);
        SplitByFFConnectedComponenent(RotData.SymmPData[IndexPatch].DualPos3D,
                                      RotData.SymmPData[IndexPatch].DualFaces,
                                      SubMeshesV, SubMeshesF, OriginalV, OriginalF);
        // OLD (one piece after the other)
        // ScalarType MaxErr=0;
        // for (size_t i = 0; i < SubMeshesV.size(); i++)
        // {
        //     std::vector<Geo::Point3<ScalarType>> CurrSymmPos;
        //     std::vector<std::vector<int>> CurrSymmFace;
        //     //WriteOBJ("Test1.obj",SubMeshesV[i], SubMeshesF[i]);
        //     // std::cout<<"Computing PATCHES"<<std::endl;
        //     if (writeDebug)
        //         std::cout << "Computing PATCHES" << std::endl;
        //     ScalarType CurrErr=0;
        //     MeshToRotPatch(SubMeshesV[i], SubMeshesF[i],
        //                    RotData.SymmPData[IndexPatch].AnchorP,
        //                    RotData.SymmPData[IndexPatch].AxisVector,
        //                    //RotData.SymmPData[IndexPatch].maxminEigenValues,
        //                    CurrErr,
        //                    CurrSymmPos, CurrSymmFace,NuMControlP,NumSamples);

        //     MaxErr=std::max(MaxErr,sqrt(CurrErr));

        //     AppendMesh(RotData.SymmPData[IndexPatch].RotSymmPos3D,
        //                RotData.SymmPData[IndexPatch].RotSymmFaces,
        //                CurrSymmPos, CurrSymmFace);
        //     // std::cout<<"DONE"<<std::endl;
        //     if (writeDebug)
        //         std::cout << "DONE" << std::endl;
        // }
        // NEW: the pieces fitted in parallel, the ones already fitted taken
        // from the cache (same result as one after the other)
        FitPieces(SubMeshesV, SubMeshesF, RotData.SymmPData[IndexPatch]);
        // RotData.SymmPData[IndexPatch].Error=MaxErr;

    }

    // OLD (dual extraction of the old library, one patch from the PatchManaging)
    // void UpdatePatchData(const Geo::PatchManaging<ScalarType> &PatchM,
    //                      const int &IndexPatch) override
    // {
    //     std::cout << "TEST0 " << IndexPatch << std::endl;
    //     assert(IndexPatch < PatchM.NumPatches());

    //     if (writeDebug)
    //     {
    //         std::cout << std::endl
    //                   << std::endl;
    //         std::cout << "*** Updating Patch " << IndexPatch << std::endl;
    //     }

    //     // allocate if needed
    //     if (IndexPatch >= RotData.SymmPData.size())
    //     {
    //         RotData.AllocateTo(IndexPatch);
    //     }

    //     if (writeDebug)
    //         std::cout << "Updating Rotational Patch" << std::endl;

    //     typename Geo::DualPatch<ScalarType>::DualParameter DualParam;
    //     DualParam.RType = RType; 
    //     DualParam.OnlyNonQuad=OnlyNonQuad;
    //     DualParam.OnlyPatch.push_back(IndexPatch);
    //     // DualParam.OnlyNonQuad = true;
    //     RotData.SymmPData[IndexPatch].DualPos3D.clear();
    //     RotData.SymmPData[IndexPatch].DualFaces.clear();
    //     RotData.SymmPData[IndexPatch].RotSymmPos3D.clear();
    //     RotData.SymmPData[IndexPatch].RotSymmFaces.clear();

    //     std::vector<std::vector<int>> PerPatchVertIDX;
    //     std::vector<std::vector<int>> PerPatchFaceIDX;
    //     std::vector<std::vector<int>> PerPatchCornerIDX;

    //     std::cout<<"Corners:"<<PatchM.NumCorners(IndexPatch)<<std::endl;
    //     if (PatchM.NumCorners(IndexPatch)>5)return;

    //     //check if there is a patch glued to itself
    //     std::vector<int> Istances;
    //     PosInstances<ScalarType>(PatchM.PData.SubPatchVertPos[IndexPatch],Istances);
    //     for (size_t i=0;i<Istances.size();i++)
    //     {
    //         assert(Istances[i]>0);
    //         if (Istances[i]>1)return;
    //     }

    //     std::cout<<"Computing DUAL"<<std::endl;

    //     bool extracted = Geo::DualPatch<ScalarType>::ExtractDual(PatchM.PData.SubPatchVertPos[IndexPatch],
    //                                                              PatchM.PData.SubPatchFaces[IndexPatch],
    //                                                              PatchM, DualParam,
    //                                                              RotData.SymmPData[IndexPatch].DualPos3D,
    //                                                              RotData.SymmPData[IndexPatch].DualFaces,
    //                                                              PerPatchVertIDX,
    //                                                              PerPatchFaceIDX,
    //                                                              PerPatchCornerIDX);
    //     std::cout<<"Done"<<std::endl;

    //     UpdateRotSymmFromDual(IndexPatch);

    //     std::cout << "Done Rotational Patches" << std::endl;

    //     RotData.UpdateNormalBox(IndexPatch);

    //     std::cout << "Done Normal Box" << std::endl;

    //     if (writeDebug)
    //         std::cout << "--------" << std::endl;
    // }

    // NEW: the dual of one patch with the current Geo::DualPatch (all the
    // patch data passed as a Geo::PrimalPatchData with this patch only)
    void UpdatePatchData(const Geo::PatchManaging<ScalarType> &PatchM,
                         const int &IndexPatch) override
    {
        assert(IndexPatch < PatchM.NumPatches());

        if (writeDebug)
        {
            std::cout << std::endl
                      << std::endl;
            std::cout << "*** Updating Patch " << IndexPatch << std::endl;
        }

        // allocate if needed
        if (IndexPatch >= (int)RotData.SymmPData.size())
            RotData.AllocateTo(IndexPatch);

        RotData.SymmPData[IndexPatch].Clear();

        if (PatchM.isEmpty(IndexPatch))
            return;

        // (as before: at most 5 corners, now MaxCorners)
        if (writeDebug)
            std::cout << "Corners:" << PatchM.NumCorners(IndexPatch) << std::endl;
        // if (PatchM.NumCorners(IndexPatch) > 5)
        if (PatchM.NumCorners(IndexPatch) > MaxCorners)
            return;

        // check if there is a patch glued to itself
        std::vector<int> Istances;
        PosInstances<ScalarType>(PatchM.PData.SubPatchVertPos[IndexPatch], Istances);
        for (size_t i = 0; i < Istances.size(); i++)
        {
            assert(Istances[i] > 0);
            if (Istances[i] > 1)
                return;
        }

        if (writeDebug)
            std::cout << "Computing DUAL" << std::endl;

        Geo::PrimalPatchData<ScalarType> PData;
        PData.PatchFaces.push_back(PatchM.PData.SubPatchFaces[IndexPatch]);
        PData.PatchVertPos.push_back(PatchM.PData.SubPatchVertPos[IndexPatch]);
        PData.PatchCorners.push_back(PatchM.PData.PatchCorners[IndexPatch]);
        PData.EdgePatchSides.push_back(PatchM.PData.EdgePatchSides[IndexPatch]);
        std::vector<int> PatchSing;
        PatchM.PatchSingularities(IndexPatch, PatchSing);
        PData.PatchSingularities.push_back(PatchSing);

        typename Geo::DualPatch<ScalarType>::DualParameter DualParam;
        DualParam.OnlyNonQuad = OnlyNonQuad;
        // NEW: the largest valence of the dual as the limit of the corners
        DualParam.MaxValence = std::max(MaxCorners, 3);
        SetDualPolicy(DualParam);

        std::vector<std::vector<int>> PerPatchFaceIDX;
        std::vector<std::vector<int>> PerPatchCornerIDX;
        Geo::DualPatch<ScalarType>::ExtractDual(PData, DualParam,
                                                RotData.SymmPData[IndexPatch].DualPos3D,
                                                RotData.SymmPData[IndexPatch].DualFaces,
                                                PerPatchFaceIDX, PerPatchCornerIDX,
                                                false, writeDebug, writeDebug);
        if (writeDebug)
            std::cout << "Done" << std::endl;

        UpdateRotSymmFromDual(IndexPatch);

        if (writeDebug)
            std::cout << "Done Rotational Patches" << std::endl;

        RotData.UpdateNormalBox(IndexPatch);

        if (writeDebug)
        {
            std::cout << "Done Normal Box" << std::endl;
            std::cout << "--------" << std::endl;
        }
    }

    void ReupdateAll(const Geo::PatchManaging<ScalarType> &PatchM)
    {
        for (size_t i = 0; i < PatchM.NumPatches(); i++)
        {
            if (PatchM.isEmpty(i))continue;
            UpdatePatchData(PatchM,i);
        }
        // NEW: and the global dual
        if (GlobalDual)
            ComputeGlobalDual(PatchM);
        else
            PrintSummary(PatchM, RotData, 0);
    }

    bool UpdateGlobalData(const Geo::PatchManaging<ScalarType> &PatchM) override
    {
        for (size_t i = 0; i < PatchM.NumPatches(); i++)
        {
            // if (PatchM.isEmpty(i))
            // (NEW: a patch never updated has no data yet)
            if ((PatchM.isEmpty(i)) && (i < RotData.SymmPData.size()))
            {
                //std::cout<<"*** CLEAR ***"<<std::endl;
                RotData.Clear(i);
            }
        }
        // NEW: the dual of all the patches, the split edges merged
        if (GlobalDual && GlobalCheck)
            ComputeGlobalDual(PatchM);
        return true;
    }

    bool IsCorrect(const Geo::PatchManaging<ScalarType> &PatchM,
                   const int &IndexPatch) const override
    {
        // assert(MaxErr > 0);
        // (MaxErr <= 0: no threshold, handled below)
        assert(IndexPatch >= 0);
        assert(IndexPatch < PatchM.NumPatches());
        assert(IndexPatch < PatchM.NumPatches());
        // assert(IndexPatch < RotData.SymmPData.size());
        // (NEW: a patch never updated is not correct)
        if (IndexPatch >= (int)RotData.SymmPData.size())
            return false;

        // std::cout << "TEST 1 " << IndexPatch << std::endl;
        if (RotData.SymmPData[IndexPatch].DualFaces.size() == 0)
            return false;
        //return true;
        if (MaxErr<=0)return true;
        // std::cout << "**** Max Error: "<<MaxErr<<std::endl;
        // std::cout << "**** Curr Error: "<<RotData.SymmPData[IndexPatch].Error<<std::endl;
        if (writeDebug)
        {
            std::cout << "**** Max Error: " << MaxErr << std::endl;
            std::cout << "**** Curr Error: " << RotData.SymmPData[IndexPatch].Error << std::endl;
        }

        return (RotData.SymmPData[IndexPatch].Error <= MaxErr);
    }

    std::string Name() const override
    {
        return std::string("rotationalsymmetry");
    }

    RotSymmetryCondition(std::vector<Geo::Point3<ScalarType>> &_InputPos3D,
                         std::vector<std::vector<int>> &_InputFaces) : InputPos3D(_InputPos3D),
                                                                       InputFaces(_InputFaces)
    {
        MaxErr = -1;
        writeDebug = false;
        ParallelFit = true;
        MaxCorners = 5;
        SplitPolicy = DS_Middle;
        GlobalDual = true;
        GlobalCheck = true;
        SideSnapRatio = 10;
        has_global_data = false;
        has_global_data_old = false;
        MaxCacheSize = 20000;
        OnlyNonQuad=false;
        NumSamples=6;
        NuMControlP=6;
        // RType=Geo::DualPatch<ScalarType>::RTypeEven;
    }
};

#endif
