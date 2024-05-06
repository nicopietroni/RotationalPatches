#ifndef ROTOSYMMETRY_DECOMPOSITION_CONDITION
#define ROTOSYMMETRY_DECOMPOSITION_CONDITION

#include <vector>
#include <field_graph/patch_managing.h>
#include <field_graph/dual_patches.h>
#include <field_graph/basic_decomposition_conditions.h>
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

    bool writeDebug;

     virtual void SaveStatus()override
    {
         RotDataOld=RotData;
        // SolvedPos3DOld=SolvedPos3D;
        // FacesOld=Faces;
    }

    virtual void RestoreStatus()override
    {
        RotData=RotDataOld;
        // DData=DDataOld;
        // SolvedPos3D=SolvedPos3DOld;
        // Faces=FacesOld;
    }

    virtual void UpdatePatchIndex(std::map<int, int> &PatchIdxRemap) override
    {
        RotData.UpdatePatchIndex(PatchIdxRemap);
    }

    void GetAllDualPatches(std::vector<std::vector<Geo::Point3<ScalarType>>> &DualPatchVert,
                            std::vector<std::vector<std::vector<int>>> &DualPatchFaces)
    {
        DualPatchFaces.clear();
        DualPatchFaces.clear();
        for (size_t i = 0; i < RotData.SymmPData.size(); i++)
        {
            std::vector<std::vector<Geo::Point3<ScalarType>>> PatchSubMeshesV;
            std::vector<std::vector<std::vector<int>>> PatchSubMeshesF;
            std::vector<std::vector<int>> OriginalV, OriginalF;
            SplitByFFConnectedComponenent(RotData.SymmPData[i].DualPos3D,
                                          RotData.SymmPData[i].DualFaces,
                                          PatchSubMeshesV, PatchSubMeshesF,
                                          OriginalV, OriginalF);
            DualPatchVert.insert(DualPatchVert.end(), PatchSubMeshesV.begin(), PatchSubMeshesV.end());
            DualPatchFaces.insert(DualPatchFaces.end(), PatchSubMeshesF.begin(), PatchSubMeshesF.end());
        }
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
        for (size_t i = 0; i < SubMeshesV.size(); i++)
        {
            std::vector<Geo::Point3<ScalarType>> CurrSymmPos;
            std::vector<std::vector<int>> CurrSymmFace;
            //WriteOBJ("Test1.obj",SubMeshesV[i], SubMeshesF[i]);
            std::cout<<"Computing PATCHES"<<std::endl;
            MeshToRotPatch(SubMeshesV[i], SubMeshesF[i],
                           RotData.SymmPData[IndexPatch].AnchorP,
                           RotData.SymmPData[IndexPatch].AxisVector,
                           //RotData.SymmPData[IndexPatch].maxminEigenValues,
                           RotData.SymmPData[IndexPatch].Error,
                           CurrSymmPos, CurrSymmFace);

            RotData.SymmPData[IndexPatch].Error=sqrt(RotData.SymmPData[IndexPatch].Error);

            AppendMesh(RotData.SymmPData[IndexPatch].RotSymmPos3D,
                       RotData.SymmPData[IndexPatch].RotSymmFaces,
                       CurrSymmPos, CurrSymmFace);
            std::cout<<"DONE"<<std::endl;
        }
    }

    void UpdatePatchData(const Geo::PatchManaging<ScalarType> &PatchM,
                         const int &IndexPatch) override
    {
        std::cout << "TEST0 " << IndexPatch << std::endl;
        assert(IndexPatch < PatchM.NumPatches());
        
        if (writeDebug)
        {
            std::cout << std::endl
                      << std::endl;
            std::cout << "*** Updating Patch " << IndexPatch << std::endl;
        }

        // allocate if needed
        if (IndexPatch >= RotData.SymmPData.size())
        {
            RotData.AllocateTo(IndexPatch);
        }

        if (writeDebug)
            std::cout << "Updating Rotational Patch" << std::endl;

        typename Geo::DualPatch<ScalarType>::DualParameter DualParam;
        DualParam.OnlyNonQuad=OnlyNonQuad;
        DualParam.OnlyPatch.push_back(IndexPatch);
        // DualParam.OnlyNonQuad = true;
        RotData.SymmPData[IndexPatch].DualPos3D.clear();
        RotData.SymmPData[IndexPatch].DualFaces.clear();
        RotData.SymmPData[IndexPatch].RotSymmPos3D.clear();
        RotData.SymmPData[IndexPatch].RotSymmFaces.clear();

        std::vector<std::vector<int>> PerPatchVertIDX;
        std::vector<std::vector<int>> PerPatchFaceIDX;
        std::vector<std::vector<int>> PerPatchCornerIDX;
        
        if (PatchM.NumCorners(IndexPatch)>5)return;
        
        std::cout<<"Computing DUAL"<<std::endl;

        bool extracted = Geo::DualPatch<ScalarType>::ExtractDual(PatchM.PData.SubPatchVertPos[IndexPatch],
                                                                 PatchM.PData.SubPatchFaces[IndexPatch],
                                                                 PatchM, DualParam,
                                                                 RotData.SymmPData[IndexPatch].DualPos3D,
                                                                 RotData.SymmPData[IndexPatch].DualFaces,
                                                                 PerPatchVertIDX,
                                                                 PerPatchFaceIDX,
                                                                 PerPatchCornerIDX);
        std::cout<<"Done"<<std::endl;

        UpdateRotSymmFromDual(IndexPatch);

        std::cout << "Done Rotational Patches" << std::endl;

        RotData.UpdateNormalBox(IndexPatch);

        std::cout << "Done Normal Box" << std::endl;

        if (writeDebug)
            std::cout << "--------" << std::endl;
    }

    void ReupdateAll(const Geo::PatchManaging<ScalarType> &PatchM)
    {
        for (size_t i = 0; i < PatchM.NumPatches(); i++)
        {
            if (PatchM.isEmpty(i))continue;
            UpdatePatchData(PatchM,i);
        }
    }

    bool UpdateGlobalData(const Geo::PatchManaging<ScalarType> &PatchM) override
    {
        for (size_t i = 0; i < PatchM.NumPatches(); i++)
        {
            if (PatchM.isEmpty(i))
            {
                //std::cout<<"*** CLEAR ***"<<std::endl;
                RotData.Clear(i);
            }
        }
        return true;
    }

    // virtual void GetPerFaceScalar(const Geo::PatchManaging<ScalarType> &PatchM,
    //                               const int &IndexPatch,
    //                               std::vector<ScalarType> &FaceV)const override
    // {
    //     // assert(IndexPatch<PatchM.NumPatches());
    //     // assert(IndexPatch<PatchM.PData.SubPatchFacesToOriginal.size());
    //     // for (size_t i=0;i<PatchM.PData.SubPatchFacesToOriginal[IndexPatch].size();i++)
    //     // {
    //     //     int IndexF=PatchM.PData.SubPatchFacesToOriginal[IndexPatch][i];
    //     //     assert(IndexF>=0);
    //     //     assert(IndexF<DData.SolvedFaceDistances.size());
    //     //     FaceV.push_back(DData.SolvedFaceDistances[IndexF]);
    //     // }
    // }

    bool IsCorrect(const Geo::PatchManaging<ScalarType> &PatchM,
                   const int &IndexPatch) const override
    {
        assert(MaxErr > 0);
        assert(IndexPatch >= 0);
        assert(IndexPatch < PatchM.NumPatches());
        assert(IndexPatch < PatchM.NumPatches());
        assert(IndexPatch < RotData.SymmPData.size());

        // std::cout << "TEST 1 " << IndexPatch << std::endl;
        if (RotData.SymmPData[IndexPatch].DualFaces.size() == 0)
            return false;
        //return true;
        if (MaxErr<=0)return true;
        std::cout << "**** Max Error: "<<MaxErr<<std::endl;
        std::cout << "**** Curr Error: "<<RotData.SymmPData[IndexPatch].Error<<std::endl;

        return (RotData.SymmPData[IndexPatch].Error <= MaxErr);
    }

    // bool IsCorrectAfterGlobalData(const Geo::PatchManaging<ScalarType> &PatchM,
    //                               const int &IndexPatch)const override
    // {
    //     return true;
    // }

    std::string Name() const override
    {
        return std::string("rotationalsymmetry");
    }

    // void Init(const ScalarType _MaxErr)
    // {
    //     MaxErr = _MaxErr;
    // }

    RotSymmetryCondition(std::vector<Geo::Point3<ScalarType>> &_InputPos3D,
                         std::vector<std::vector<int>> &_InputFaces) : InputPos3D(_InputPos3D),
                                                                       InputFaces(_InputFaces)
    {
        MaxErr = -1;
        writeDebug = true;
        OnlyNonQuad=false;
    }
};

#endif
