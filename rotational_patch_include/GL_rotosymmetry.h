#ifndef GL_ROTOSYMMETRY
#define GL_ROTOSYMMETRY

#include <GL_functions/GLDrawBase.h>
#include <GL_functions/GLDrawMesh.h>
#include "rotosymmetry_decomposition_conditions.h"
#include <color_functions.h>

template <class ScalarType>
class GL_Rotosymmetry
{

	static void glDrawAxis(const Geo::Point3<ScalarType> &AnchorP,
						   const Geo::Point3<ScalarType> &RotAxis,
						   const Geo::Point3<ScalarType> &PatchColor,
						   const ScalarType &Size)
	{
		// Geo::Point3<ScalarType> P0=AnchorP-RotAxis*Size;
		Geo::Point3<ScalarType> P1 = AnchorP + RotAxis * Size;
		GLDraw::GLDrawSegment<ScalarType>(AnchorP, P1, 5, 10, PatchColor, PatchColor);
	}

	static void GLDrawPatch(const std::vector<Geo::Point3<ScalarType>> &VertPos,
							const std::vector<std::vector<int>> &Faces,
							const std::vector<Geo::Point3<ScalarType>> &FaceNormal,
							const std::vector<Geo::Point3<ScalarType>> &VertNormal,
							Geo::Point3<ScalarType> &PatchColor,
							ScalarType Alpha,
							const std::vector<Geo::Point3<ScalarType>> *VertCol = NULL)
	{
		//GLDraw::glColorAlpha(PatchColor, Alpha);
		GLDraw::glColor(PatchColor);
		// GLDraw::DrawSurfaceMesh<ScalarType>(VertPos, Faces, FaceNormal,
		// 									VertNormal, true, false, true,
		// 									false);
		// NEW: optional per vertex colors
		std::vector<Geo::Point3<ScalarType>> *VCol = NULL;
		if ((VertCol != NULL) && (VertCol->size() == VertPos.size()))
			VCol = const_cast<std::vector<Geo::Point3<ScalarType>> *>(VertCol);
		GLDraw::DrawSurfaceMesh<ScalarType>(VertPos, Faces, FaceNormal,
											VertNormal, true, false, true,
											false, GLDraw::TRTriangle, NULL, VCol);
	}

public:
	static void GLDraw(const RotSymmetryCondidionData<ScalarType> &RotData,
					   const ScalarType &MaxErr,
					   bool drawDual = true,
					   bool DrawRotSym = true,
					   int DrawPatch = -1,
					   // NEW: the color of each patch (NULL: scattered as before)
					   const std::vector<Geo::Point3<ScalarType>> *PatchCol = NULL,
					   // NEW: per patch per vertex colors of the rotational patches
					   const std::vector<std::vector<Geo::Point3<ScalarType>>> *VertCol = NULL)
	{
		//assert(RotData.IsCoherent());
		for (size_t i = 0; i < RotData.SymmPData.size(); i++)
		{
			if ((DrawPatch != -1) && (i != DrawPatch))
				continue;

			if (drawDual)
			{
				if (RotData.SymmPData[i].DualPos3D.size() > 0)
				{
					
					//GLDraw::glColor(Geo::Point3<ScalarType>(0.8, 0.8, 0.8));
					GLDraw::GLDrawBorders<ScalarType>(RotData.SymmPData[i].DualPos3D,
													  RotData.SymmPData[i].DualFaces,
													  RotData.SymmPData[i].DualNextF, 5);
					Geo::Point3<ScalarType> Col(1.0, 1.0, 1.0);
					GLDrawPatch(RotData.SymmPData[i].DualPos3D,
								RotData.SymmPData[i].DualFaces,
								RotData.SymmPData[i].DualFaceNorm,
								RotData.SymmPData[i].DualVertNorm, Col,0.5);
				}
			}
			if (DrawRotSym)
			{
				if (RotData.SymmPData[i].RotSymmFaces.size() > 0)
				{
					ScalarType ScaleVal = RotData.SymmPData[i].BBox.Diag() * 0.5;
					Geo::Point3<ScalarType> Col = Geo::ScatterColor<ScalarType>(RotData.SymmPData.size(), i);
					if ((PatchCol != NULL) && (i < PatchCol->size()))
						Col = (*PatchCol)[i];
					const std::vector<Geo::Point3<ScalarType>> *CurrVertCol = NULL;
					if ((VertCol != NULL) && (i < VertCol->size()))
						CurrVertCol = &(*VertCol)[i];

					Geo::Point3<ScalarType> Anchor = RotData.SymmPData[i].AnchorP;
					Geo::Point3<ScalarType> Axis = RotData.SymmPData[i].AxisVector;
					glDrawAxis(Anchor, Axis, Col, ScaleVal);

					GLDraw::glColor(Geo::Point3<ScalarType>(0.8, 0.8, 0.8));

					GLDraw::GLDrawBorders<ScalarType>(RotData.SymmPData[i].RotSymmPos3D,
													  RotData.SymmPData[i].RotSymmFaces,
													  RotData.SymmPData[i].RotSymmNextF, 5);

					GLDrawPatch(RotData.SymmPData[i].RotSymmPos3D,
								RotData.SymmPData[i].RotSymmFaces,
								RotData.SymmPData[i].RotSymmFaceNorm,
								RotData.SymmPData[i].RotSymmVertNorm, Col, 0.5, CurrVertCol);
				}
			}
		}
	}
};

#endif
