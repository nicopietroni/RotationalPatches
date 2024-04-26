#ifndef ROTOSYMMETRY_ERROR
#define ROTOSYMMETRY_ERROR

#include "cubic_b_spline.h"
#include "spline_curve_fitting.h"
#include <Eigen/Dense>
#include <iostream>
#include <sstream>
#include <fstream>
#include <thread>
#include <Eigen/Core>
// #include <igl/opengl/glfw/Viewer.h>
// #include <igl/read_triangle_mesh.h>
#include <vector>
#include <cmath>
// #include <igl/boundary_loop.h>
// #include <igl/per_vertex_normals.h>
#include <Eigen/Dense>
#include <cmath>
#include <igl/blue_noise.h>
#include <unordered_map>
#include <unordered_set>
#include <Eigen/Sparse>
#include <Eigen/SparseLU>
#include <igl/triangle_triangle_adjacency.h>
#include <eigen_interface.h>
#include <mesh_functions.h>

const double PI = 3.14159265358979323846;

template <class ScalarType>
class RotoSymmetry
{
	const double PI = 3.14159265358979323846;

	static void convMeshToRotPatch(
		Eigen::MatrixXd &V,					// input: mesh vertices
		Eigen::MatrixXi &F,					// input: mesh faces
		Eigen::MatrixXd &N,					// input: mesh normals
		Eigen::Vector3d &pointP,			// output: axis anchor point
		Eigen::Vector3d &AxisVector,		// output: axis direction vector
		Eigen::Vector3d &maxminEigenValues, // output: max, min, max/min eigenvalues
		double &error,						// output, the approximation error
		Eigen::MatrixXd &V_RP,				// output: vertices of the rotational patch
		Eigen::MatrixXi &F_RP				// output: faces of the rotational patch
	)
	{
		SplineCurveFitting scf; // to use the functions in "spline_curve_fitting.h"
		double scaleFactor = 0.0;
		scf.unitizeMeshBoundingBox(V, F, scaleFactor); // unitize the mesh
		igl::per_face_normals(V, F, N);				   // get normal

		// finds best-fit axis
		scf.getMinAxis(V, F, N, pointP, AxisVector, maxminEigenValues);
		// std::cout << "the max eigen : " << maxminEigenValues[0] << std::endl;
		// std::cout << "the min eigen : " << maxminEigenValues[1] << std::endl;
		// std::cout << "the max/min eigen : " << maxminEigenValues[2] << std::endl;

		// use a half-plane to collect spatial points
		Eigen::MatrixXd V_projectedPts = scf.CalculateProjectedPoints(V, F, pointP, AxisVector);
		Eigen::MatrixXd V_N; // vertex normal
		igl::per_vertex_normals(V, F, V_N);
		Eigen::MatrixXd V_normal(V.rows(), 3);
		for (int i = 0; i < V.rows(); i++)
		{
			V_normal.row(i) = V.row(i) + 0.01 * V_N.row(i);
		}
		Eigen::MatrixXd V_nor_projPts = scf.CalculateProjectedPoints(V_normal, F, pointP, AxisVector);

		// project the collected vertices to XY plane
		Eigen::MatrixXd V_ptsOnXYPlane = scf.TransformPointsToLocalSystem(V_projectedPts, pointP, AxisVector);
		Eigen::MatrixXd V_nor_ptsOnXYPlane = scf.TransformPointsToLocalSystem(V_nor_projPts, pointP, AxisVector);
		std::vector<Eigen::Vector2d> testPoints;
		for (int i = 0; i < V_ptsOnXYPlane.rows(); ++i)
		{
			testPoints.push_back(Eigen::Vector2d(V_ptsOnXYPlane(i, 0), V_ptsOnXYPlane(i, 1)));
		}

		// find the best-fit b-spline curve on XY plane
		CubicBSplineCurve curve(0.002); // store the derived b-spline curve
		int numContrlPts = 8;
		int maxIterNum = 10;
		double smoothWeight1 = 1e-2; // minimize the integral of P''(t)
		double smoothWeight2 = 1e-2; // minimize the integral of P'(t)
		double eplison = 1e-3;
		vector<int> samplePtIDs;
		vector<Vector2d> testPtNormals;
		for (int i = 0; i < V_ptsOnXYPlane.rows(); ++i)
		{
			Eigen::Vector2d this_NV = Eigen::Vector2d(V_nor_ptsOnXYPlane(i, 0) - V_ptsOnXYPlane(i, 0),
													  V_nor_ptsOnXYPlane(i, 1) - V_ptsOnXYPlane(i, 1));
			testPtNormals.push_back(this_NV.normalized());
		}
		error = scf.FitCurveByFarSampling_normal(testPoints, testPtNormals, curve, numContrlPts, maxIterNum, smoothWeight1, smoothWeight2, eplison, samplePtIDs);
		std::cout << "similarity (error) = " << error << std::endl;

		// Codes below are only needed for visualization, can be commented out for the segmentation algorithm
		// ==============================================================================================================
		// map the best-spline curve back to spatial plane (profile curve)
		// retrieve ctrl pts and pts from the b-spline curve
		std::vector<Eigen::Vector2d> bSplineCtrlPts = curve.getControls();
		std::vector<Eigen::Vector2d> bSplinePts = curve.getSamples();

		Eigen::MatrixXd bSplinePtsMatrix(bSplinePts.size(), 3);
		for (size_t i = 0; i < bSplinePts.size(); ++i)
		{
			bSplinePtsMatrix.block<1, 2>(i, 0) = bSplinePts[i].transpose();
			bSplinePtsMatrix(i, 2) = 0;
		}
		Eigen::MatrixXd bSplinePtsOnSpatialPlane = scf.TransformPointsToGlobalSystem(bSplinePtsMatrix, pointP, AxisVector);

		// contruct the rotational patch from the axis and profile curve
		double minArcAngle, maxArcAngle;
		scf.ExtractArcRangle(V, minArcAngle, maxArcAngle, pointP, AxisVector); // get the max and min angle as the arc range
		scf.createRotationalPatch(bSplinePtsOnSpatialPlane, pointP, AxisVector, minArcAngle, maxArcAngle, V_RP, F_RP, 50, 50);

		// rescale the patch back to the original size
		pointP *= 1.0 / scaleFactor;
		V *= 1.0 / scaleFactor;
		V_RP *= 1.0 / scaleFactor;
		// ==============================================================================================================

		std::cout << "size of the visulization mesh " << V_RP.rows() << std::endl;
	}

public:
	// fit a mesh with a rotational patch
	static void MeshToRotPatch(const std::vector<Geo::Point3<ScalarType>> &VertPos,
							   const std::vector<std::vector<int>> &Faces,
							   Geo::Point3<ScalarType> &pointP,
							   Geo::Point3<ScalarType> &AxisVector,
							   Geo::Point3<ScalarType> &maxminEigenValues,
							   ScalarType &error,
							   std::vector<Geo::Point3<ScalarType>> &VertRot,
							   std::vector<std::vector<int>> &FacesRot)
	{
		std::vector<Geo::Point3<ScalarType>> FaceNormals, VertNormals;
		ComputeNormals(VertPos, Faces, FaceNormals, VertNormals);

		Eigen::MatrixXi F;
		Eigen::MatrixXd V;
		Eigen::MatrixXd N;
		EigenInterface<ScalarType>::GetTriMeshData(VertPos, Faces, F, V);

		EigenInterface<ScalarType>::GetVertData(FaceNormals, N);

		Eigen::Vector3d Eig_pointP, Eig_AxisVector, Eig_maxminEigenValues;
		Eigen::MatrixXd V_RP; // output: vertices of the rotational patch
		Eigen::MatrixXi F_RP;
		convMeshToRotPatch(V, F, N, Eig_pointP, Eig_AxisVector,
						   Eig_maxminEigenValues, error, V_RP, F_RP);

		EigenInterface<ScalarType>::GetTriMeshData(F_RP, V_RP, VertRot, FacesRot);

		pointP = EigenInterface<ScalarType>::ToPoint3(Eig_pointP);
		AxisVector = EigenInterface<ScalarType>::ToPoint3(Eig_AxisVector);
		maxminEigenValues = EigenInterface<ScalarType>::ToPoint3(Eig_maxminEigenValues);
	}
};

#endif
