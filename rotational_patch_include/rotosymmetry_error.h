#ifndef ROTOSYMMETRY_ERROR
#define ROTOSYMMETRY_ERROR

// // #include "cubic_b_spline.h"
// // #include "spline_curve_fitting.h"
// // #include <Eigen/Dense>
// // #include <iostream>
// // #include <sstream>
// // #include <fstream>
// // #include <thread>
// // #include <Eigen/Core>
// // // #include <igl/opengl/glfw/Viewer.h>
// // // #include <igl/read_triangle_mesh.h>
// // #include <vector>
// // #include <cmath>
// // // #include <igl/boundary_loop.h>
// // // #include <igl/per_vertex_normals.h>
// // #include <Eigen/Dense>
// // #include <cmath>
// // #include <igl/blue_noise.h>
// // #include <unordered_map>
// // #include <unordered_set>
// // #include <Eigen/Sparse>
// // #include <Eigen/SparseLU>
// // #include <igl/triangle_triangle_adjacency.h>
// // #include <eigen_interface.h>
// // #include <mesh_functions.h>

// // const double PI = 3.14159265358979323846;

// // template <class ScalarType>
// // class RotoSymmetry
// // {
// // 	const double PI = 3.14159265358979323846;

// // 	static void convMeshToRotPatch(
// // 		Eigen::MatrixXd &V,					// input: mesh vertices
// // 		Eigen::MatrixXi &F,					// input: mesh faces
// // 		Eigen::MatrixXd &N,					// input: mesh normals
// // 		Eigen::Vector3d &pointP,			// output: axis anchor point
// // 		Eigen::Vector3d &AxisVector,		// output: axis direction vector
// // 		Eigen::Vector3d &maxminEigenValues, // output: max, min, max/min eigenvalues
// // 		double &error,						// output, the approximation error
// // 		Eigen::MatrixXd &V_RP,				// output: vertices of the rotational patch
// // 		Eigen::MatrixXi &F_RP				// output: faces of the rotational patch
// // 	)
// // 	{
// // 		SplineCurveFitting scf; // to use the functions in "spline_curve_fitting.h"
// // 		double scaleFactor = 0.0;
// // 		scf.unitizeMeshBoundingBox(V, F, scaleFactor); // unitize the mesh
// // 		igl::per_face_normals(V, F, N);				   // get normal

// // 		// finds best-fit axis
// // 		scf.getMinAxis(V, F, N, pointP, AxisVector, maxminEigenValues);
// // 		// std::cout << "the max eigen : " << maxminEigenValues[0] << std::endl;
// // 		// std::cout << "the min eigen : " << maxminEigenValues[1] << std::endl;
// // 		// std::cout << "the max/min eigen : " << maxminEigenValues[2] << std::endl;

// // 		// use a half-plane to collect spatial points
// // 		Eigen::MatrixXd V_projectedPts = scf.CalculateProjectedPoints(V, F, pointP, AxisVector);
// // 		Eigen::MatrixXd V_N; // vertex normal
// // 		igl::per_vertex_normals(V, F, V_N);
// // 		Eigen::MatrixXd V_normal(V.rows(), 3);
// // 		for (int i = 0; i < V.rows(); i++)
// // 		{
// // 			V_normal.row(i) = V.row(i) + 0.01 * V_N.row(i);
// // 		}
// // 		Eigen::MatrixXd V_nor_projPts = scf.CalculateProjectedPoints(V_normal, F, pointP, AxisVector);

// // 		// project the collected vertices to XY plane
// // 		Eigen::MatrixXd V_ptsOnXYPlane = scf.TransformPointsToLocalSystem(V_projectedPts, pointP, AxisVector);
// // 		Eigen::MatrixXd V_nor_ptsOnXYPlane = scf.TransformPointsToLocalSystem(V_nor_projPts, pointP, AxisVector);
// // 		std::vector<Eigen::Vector2d> testPoints;
// // 		for (int i = 0; i < V_ptsOnXYPlane.rows(); ++i)
// // 		{
// // 			testPoints.push_back(Eigen::Vector2d(V_ptsOnXYPlane(i, 0), V_ptsOnXYPlane(i, 1)));
// // 		}

// // 		// find the best-fit b-spline curve on XY plane
// // 		CubicBSplineCurve curve(0.002); // store the derived b-spline curve
// // 		int numContrlPts = 8;
// // 		int maxIterNum = 10;
// // 		double smoothWeight1 = 1e-2; // minimize the integral of P''(t)
// // 		double smoothWeight2 = 1e-2; // minimize the integral of P'(t)
// // 		double eplison = 1e-3;
// // 		vector<int> samplePtIDs;
// // 		vector<Vector2d> testPtNormals;
// // 		for (int i = 0; i < V_ptsOnXYPlane.rows(); ++i)
// // 		{
// // 			Eigen::Vector2d this_NV = Eigen::Vector2d(V_nor_ptsOnXYPlane(i, 0) - V_ptsOnXYPlane(i, 0),
// // 													  V_nor_ptsOnXYPlane(i, 1) - V_ptsOnXYPlane(i, 1));
// // 			testPtNormals.push_back(this_NV.normalized());
// // 		}
// // 		error = scf.FitCurveByFarSampling_normal(testPoints, testPtNormals, curve, numContrlPts, maxIterNum, smoothWeight1, smoothWeight2, eplison, samplePtIDs);
// // 		std::cout << "similarity (error) = " << error << std::endl;

// // 		// Codes below are only needed for visualization, can be commented out for the segmentation algorithm
// // 		// ==============================================================================================================
// // 		// map the best-spline curve back to spatial plane (profile curve)
// // 		// retrieve ctrl pts and pts from the b-spline curve
// // 		std::vector<Eigen::Vector2d> bSplineCtrlPts = curve.getControls();
// // 		std::vector<Eigen::Vector2d> bSplinePts = curve.getSamples();

// // 		Eigen::MatrixXd bSplinePtsMatrix(bSplinePts.size(), 3);
// // 		for (size_t i = 0; i < bSplinePts.size(); ++i)
// // 		{
// // 			bSplinePtsMatrix.block<1, 2>(i, 0) = bSplinePts[i].transpose();
// // 			bSplinePtsMatrix(i, 2) = 0;
// // 		}
// // 		Eigen::MatrixXd bSplinePtsOnSpatialPlane = scf.TransformPointsToGlobalSystem(bSplinePtsMatrix, pointP, AxisVector);

// // 		// contruct the rotational patch from the axis and profile curve
// // 		double minArcAngle, maxArcAngle;
// // 		scf.ExtractArcRangle(V, minArcAngle, maxArcAngle, pointP, AxisVector); // get the max and min angle as the arc range
// // 		scf.createRotationalPatch(bSplinePtsOnSpatialPlane, pointP, AxisVector, minArcAngle, maxArcAngle, V_RP, F_RP, 50, 50);

// // 		// rescale the patch back to the original size
// // 		pointP *= 1.0 / scaleFactor;
// // 		V *= 1.0 / scaleFactor;
// // 		V_RP *= 1.0 / scaleFactor;
// // 		// ==============================================================================================================

// // 		std::cout << "size of the visulization mesh " << V_RP.rows() << std::endl;
// // 	}

// // public:
// // 	// fit a mesh with a rotational patch
// // 	static void MeshToRotPatch(const std::vector<Geo::Point3<ScalarType>> &VertPos,
// // 							   const std::vector<std::vector<int>> &Faces,
// // 							   Geo::Point3<ScalarType> &pointP,
// // 							   Geo::Point3<ScalarType> &AxisVector,
// // 							   Geo::Point3<ScalarType> &maxminEigenValues,
// // 							   ScalarType &error,
// // 							   std::vector<Geo::Point3<ScalarType>> &VertRot,
// // 							   std::vector<std::vector<int>> &FacesRot)
// // 	{
// // 		std::vector<Geo::Point3<ScalarType>> FaceNormals, VertNormals;
// // 		ComputeNormals(VertPos, Faces, FaceNormals, VertNormals);

// // 		Eigen::MatrixXi F;
// // 		Eigen::MatrixXd V;
// // 		Eigen::MatrixXd N;
// // 		EigenInterface<ScalarType>::GetTriMeshData(VertPos, Faces, F, V);

// // 		EigenInterface<ScalarType>::GetVertData(FaceNormals, N);

// // 		Eigen::Vector3d Eig_pointP, Eig_AxisVector, Eig_maxminEigenValues;
// // 		Eigen::MatrixXd V_RP; // output: vertices of the rotational patch
// // 		Eigen::MatrixXi F_RP;
// // 		convMeshToRotPatch(V, F, N, Eig_pointP, Eig_AxisVector,
// // 						   Eig_maxminEigenValues, error, V_RP, F_RP);

// // 		EigenInterface<ScalarType>::GetTriMeshData(F_RP, V_RP, VertRot, FacesRot);

// // 		pointP = EigenInterface<ScalarType>::ToPoint3(Eig_pointP);
// // 		AxisVector = EigenInterface<ScalarType>::ToPoint3(Eig_AxisVector);
// // 		maxminEigenValues = EigenInterface<ScalarType>::ToPoint3(Eig_maxminEigenValues);
// // 	}
// // };

// // for optimization solver
// #include "stdafx.h"
// #include <stdlib.h>
// #include <stdio.h>
// #include <math.h>
// #include "optimization.h"
// using namespace alglib;

// // for autodiff
// #include "badiff.h"
// using namespace fadbad;

// // main part
// #include <spline_curve_fitting.h>
// #include <Eigen/Dense>
// #include <igl/read_triangle_mesh.h>
// #include <igl/per_vertex_normals.h>

// // global variables only for debug and visualization
// // Eigen::MatrixXd testPts1;
// // Eigen::MatrixXd testPts2;
// // Eigen::MatrixXd test3;
// std::vector<Eigen::Vector3d> allTestPts;
// std::vector<Eigen::Vector3d> allTarPts;

// std::vector<Eigen::Vector3d> sortedMeshCorners;
// std::vector<std::vector<Eigen::Vector3d>> sortedMeshBoundaries;
// SplineCurveFitting scf;
// Eigen::MatrixXd V;
// Eigen::MatrixXi F;
// Eigen::MatrixXd N;
// double optError;

// static void function_grad(
// 	const real_1d_array &x, // initial value of the design variables
// 	double &func,			// obj function value
// 	real_1d_array &grad,	// gradient
// 	void *ptr)
// {
// 	// the function for calculating the obj function value and gradient

// 	// ========================== subgoal 1: closeness ================================
// 	// division density
// 	int uDivisions = 5;
// 	int vDivisions = 5;

// 	double func_closeness = 0.0;
// 	std::vector<double> grad_closeness(33, 0.0);

// 	// get initial control points from the x
// 	//  x contains 11 vertices.first 8 -- > the profile curve, last three-- > arc
// 	std::vector<Eigen::Vector3d> controlPoints;
// 	std::vector<Eigen::Vector3d> controlPoints_profile;
// 	std::vector<Eigen::Vector3d> controlPoints_arc;
// 	for (int i = 0; i < x.length(); i += 3)
// 	{
// 		// cout << "x = " << x[i] << "; " << x[i + 1] << "; " << x[i + 2] << "; " << endl;
// 		controlPoints.push_back(Eigen::Vector3d(x[i], x[i + 1], x[i + 2]));
// 		if (i < 24)
// 		{
// 			controlPoints_profile.push_back(Eigen::Vector3d(x[i], x[i + 1], x[i + 2]));
// 		}
// 		else
// 		{
// 			controlPoints_arc.push_back(Eigen::Vector3d(x[i], x[i + 1], x[i + 2]));
// 		}
// 	}

// 	allTestPts.clear();
// 	allTarPts.clear();
// 	// auto segmentPoints = divideCurveEqually(controlPoints_profile, vDivisions); // divide the b-spline curve by length

// 	// find the closest point
// 	for (int i = 0; i <= uDivisions; i++)
// 	{
// 		for (int j = 0; j <= vDivisions; j++)
// 		{

// 			// get the current point form its (u,v)
// 			double u = i / (double)uDivisions;
// 			double v = j / (double)vDivisions * (double)(controlPoints_profile.size() - 3); // v is from 0 to number of segments of the b-spline curve
// 			// cout << " u = " << u << " ; v = " << v << endl << endl;

// 			// get the test point
// 			Eigen::Vector3d P1(controlPoints_arc[0]);
// 			Eigen::Vector3d P2(controlPoints_arc[1]);
// 			Eigen::Vector3d P3(controlPoints_arc[2]);
// 			Eigen::Vector3d AC = P3 - P1;
// 			Eigen::Vector3d AB = P2 - P1;
// 			Eigen::Vector3d normalV = AB.cross(AC);
// 			Eigen::Vector3d toCircumsphereCenter = (normalV.cross(AB) * AC.squaredNorm() + AC.cross(normalV) * AB.squaredNorm()) * pow(normalV.squaredNorm(), -1) * 0.5;
// 			Eigen::Vector3d center = P1 + toCircumsphereCenter;
// 			double arcAngle = acos((center - P1).dot(center - P3) * pow((center - P1).squaredNorm(), -0.5) * pow((center - P3).squaredNorm(), -0.5));
// 			double angle = arcAngle * u;
// 			Eigen::Vector3d bsplinepoint = scf.calculateBSplinePoint(controlPoints_profile, v);
// 			Eigen::Vector3d vectorFromCenterToPoint = bsplinepoint - center;
// 			Eigen::Vector3d rotationAxis = AB.cross(AC) * pow(AB.cross(AC).squaredNorm(), -0.5);
// 			Eigen::Vector3d crossProduct = rotationAxis.cross(vectorFromCenterToPoint);
// 			double dotProduct = rotationAxis.dot(vectorFromCenterToPoint);
// 			Eigen::Vector3d thisPt = center + vectorFromCenterToPoint * cos(angle) + crossProduct * sin(angle) + rotationAxis * dotProduct * (1 - cos(angle));

// 			// cout << " bsplinepoint = " << bsplinepoint.x() << " " << bsplinepoint.y() << " " << bsplinepoint.z() << endl;
// 			// cout << "P1 = " << P1.x() << " " << P1.y() << " " << P1.z() << endl;
// 			// cout << "this point 1 = " << thisPt.x() << " " << thisPt.y() << " " << thisPt.z() << endl;

// 			// get the closest point
// 			Eigen::Vector3d ptOnTarBrep;
// 			if (i == 0)
// 			{
// 				if (j == 0)
// 				{
// 					ptOnTarBrep = sortedMeshCorners[0];
// 				}
// 				else if (j == vDivisions)
// 				{
// 					ptOnTarBrep = sortedMeshCorners[3];
// 				}
// 				else
// 				{
// 					ptOnTarBrep = scf.closestPointToPolyline(thisPt, sortedMeshBoundaries[3]);
// 				}
// 			}
// 			else if (i == uDivisions)
// 			{
// 				if (j == 0)
// 				{
// 					ptOnTarBrep = sortedMeshCorners[1];
// 				}
// 				else if (j == vDivisions)
// 				{
// 					ptOnTarBrep = sortedMeshCorners[2];
// 				}
// 				else
// 				{
// 					ptOnTarBrep = scf.closestPointToPolyline(thisPt, sortedMeshBoundaries[1]);
// 				}
// 			}
// 			else if (j == 0)
// 			{
// 				ptOnTarBrep = scf.closestPointToPolyline(thisPt, sortedMeshBoundaries[0]);
// 			}
// 			else if (j == vDivisions)
// 			{
// 				ptOnTarBrep = scf.closestPointToPolyline(thisPt, sortedMeshBoundaries[2]);
// 			}
// 			else
// 			{
// 				Eigen::VectorXd sqrD; // Squared distances from P to the mesh
// 				Eigen::VectorXi I;	  // Indices of the closest triangle face for each point in P
// 				Eigen::MatrixXd thisPt_matrix = thisPt.transpose();
// 				Eigen::MatrixXd ptOnTarBrep_matrix(1, 3);
// 				// cout << "this point = " << thisPt.transpose() << endl;
// 				igl::point_mesh_squared_distance(thisPt_matrix, V, F, sqrD, I, ptOnTarBrep_matrix);
// 				ptOnTarBrep = ptOnTarBrep_matrix.row(0);
// 			}

// 			// if(times == 0){ allTestPts.push_back(thisPt); allTarPts.push_back(ptOnTarBrep);  }

// 			allTestPts.push_back(thisPt);
// 			allTarPts.push_back(ptOnTarBrep);

// 			// formulate the function
// 			B<double> Bu, Bv, Bf;
// 			std::vector<B<double>> BthisPt;
// 			std::vector<B<double>> BtarPt;
// 			std::vector<B<double>> Bcontrlpts; // 8 profile + 3 arc

// 			// initialization
// 			Bu = u;
// 			Bv = v;
// 			BtarPt = {ptOnTarBrep.x(), ptOnTarBrep.y(), ptOnTarBrep.z()};
// 			for (int i = 0; i < 33; i++)
// 			{
// 				Bcontrlpts.push_back(x[i]);
// 			}

// 			// cout << "this distance  = " << (thisPt-ptOnTarBrep).squaredNorm() << endl;
// 			// Calculate function after initializing differentiation
// 			Bf = scf.objFunc_closeness(Bcontrlpts, Bu, Bv, BtarPt);
// 			Bf.diff(0, 1);

// 			// Calculate gradients with respect to the control points
// 			for (int k = 0; k < Bcontrlpts.size(); k++)
// 			{
// 				grad_closeness[k] += Bcontrlpts[k].d(0);
// 			}

// 			// Objective function value
// 			func_closeness += Bf.x();
// 			// cout << "funcValue = " << funcValue << " ; Bf.x() = " << Bf.x() << endl;
// 		}
// 	}
// 	// =============================================================================

// 	// ======================= subgoal 2: smoothness ================================
// 	// minimize the integral of first order derivative and second order derivative
// 	// formulate the function
// 	B<double> Bf_smooth;
// 	std::vector<B<double>> Bcontrlpts_profile;
// 	for (int i = 0; i < 24; i++)
// 	{
// 		Bcontrlpts_profile.push_back(x[i]);
// 	}
// 	Bf_smooth = scf.objFunc_smoothness(Bcontrlpts_profile);
// 	Bf_smooth.diff(0, 1);

// 	// Calculate gradients with respect to the control points
// 	std::vector<double> grad_smoothness(33, 0.0);
// 	for (int k = 0; k < Bcontrlpts_profile.size(); k++)
// 	{
// 		grad_smoothness[k] += Bcontrlpts_profile[k].d(0);
// 	}
// 	double func_smoothness = Bf_smooth.x();
// 	// =============================================================================

// 	// ======================= sum up all subgoals ================================
// 	// cout << " iteration " << iter << ";  func_closeness = " << func_closeness << ";  func_smoothness = " << func_smoothness << endl;
// 	// iter++;

// 	// final objective fun and gradient
// 	double w_smoothness = 0.1;
// 	func = func_closeness + func_smoothness * w_smoothness;
// 	for (size_t i = 0; i < grad_closeness.size(); ++i)
// 	{
// 		grad[i] = grad_closeness[i] + grad_smoothness[i] * w_smoothness;
// 	}
// 	// =============================================================================

// 	optError = func_closeness;
// }

// double optimization(real_1d_array &x)
// {

// 	optError = 0.0;

// 	// printf("%s\n", x.tostring(2).c_str()); // EXPECTED: [-3,3]
// 	double epsg = 0;	  // gradient based
// 	double epsf = 1e-4;	  // obj func value
// 	double epsx = 1e-4;	  // step length based
// 	ae_int_t maxits = 30; // max iteration number

// 	minlbfgsstate state;
// 	minlbfgscreate(x.length(), x, state);
// 	minlbfgssetcond(state, epsg, epsf, epsx, maxits);
// 	// minlbfgssetscale(state, s);
// 	minlbfgsreport rep;

// 	alglib::minlbfgsoptimize(state, function_grad);

// 	minlbfgsresults(state, x, rep);
// 	// printf("%s\n", x.tostring(2).c_str()); // EXPECTED: [-3,3]

// 	// cout << "iteration number = " << rep.iterationscount << endl;
// 	// cout << "NFEV  number = " << rep.nfev << endl;
// 	// cout << "TerminationType  = " << rep.terminationtype << endl;

// 	return optError;
// }

// // fit a mesh with a rotational patch
// void convMeshToRotPatch(
// 	Eigen::MatrixXd &V,					  // input: mesh vertices
// 	Eigen::MatrixXi &F,					  // input: mesh faces
// 	Eigen::MatrixXd &N,					  // input: mesh normals
// 	Eigen::Vector3d &pointP,			  // output: initial axis anchor point
// 	Eigen::Vector3d &AxisVector,		  // output: initial axis direction vector
// 	Eigen::Vector3d &optimizedPointP,	  // output: optimized axis anchor point
// 	Eigen::Vector3d &optimizedAxisVector, // output: optimized axis direction vector
// 	Eigen::Vector3d &maxminEigenValues,	  // output: max, min, max/min eigenvalues
// 	double &error,						  // output, the approximation error
// 	Eigen::MatrixXd &V_RP,				  // output: vertices of the rotational patch
// 	Eigen::MatrixXi &F_RP				  // output: faces of the rotational patch
// )
// {
// 	// SplineCurveFitting scf; // to use the functions in "spline_curve_fitting.h"
// 	// double scaleFactor = 0.0;
// 	// scf.unitizeMeshBoundingBox(V, F, scaleFactor); // unitize the mesh
// 	igl::per_face_normals(V, F, N); // get normal

// 	// finds best-fit axis
// 	// ==============================================================================================================
// 	scf.getMinAxis(V, F, N, pointP, AxisVector, maxminEigenValues);
// 	// std::cout << "the max eigen : " << maxminEigenValues[0] << std::endl;
// 	// std::cout << "the min eigen : " << maxminEigenValues[1] << std::endl;
// 	// std::cout << "the max/min eigen : " << maxminEigenValues[2] << std::endl;
// 	// ==============================================================================================================

// 	// use a half-plane to collect spatial points
// 	// ==============================================================================================================
// 	Eigen::MatrixXd V_projectedPts = scf.CalculateProjectedPoints(V, F, pointP, AxisVector);
// 	Eigen::MatrixXd V_N; // vertex normal
// 	igl::per_vertex_normals(V, F, V_N);
// 	Eigen::MatrixXd V_normal(V.rows(), 3);
// 	for (int i = 0; i < V.rows(); i++)
// 	{
// 		V_normal.row(i) = V.row(i) + 0.01 * V_N.row(i);
// 	}
// 	Eigen::MatrixXd V_nor_projPts = scf.CalculateProjectedPoints(V_normal, F, pointP, AxisVector);
// 	// ==============================================================================================================

// 	// project the collected vertices to XY plane
// 	// ==============================================================================================================
// 	Eigen::MatrixXd V_ptsOnXYPlane = scf.TransformPointsToLocalSystem(V_projectedPts, pointP, AxisVector);
// 	Eigen::MatrixXd V_nor_ptsOnXYPlane = scf.TransformPointsToLocalSystem(V_nor_projPts, pointP, AxisVector);
// 	std::vector<Eigen::Vector2d> testPoints;
// 	for (int i = 0; i < V_ptsOnXYPlane.rows(); ++i)
// 	{
// 		testPoints.push_back(Eigen::Vector2d(V_ptsOnXYPlane(i, 0), V_ptsOnXYPlane(i, 1)));
// 	}
// 	// ==============================================================================================================

// 	// find the best-fit b-spline curve on XY plane
// 	// ==============================================================================================================
// 	CubicBSplineCurve curve(0.002); // store the derived b-spline curve
// 	int numContrlPts = 8;
// 	int maxIterNum = 10;
// 	double smoothWeight1 = 1e-2; // minimize the integral of P''(t)
// 	double smoothWeight2 = 1e-2; // minimize the integral of P'(t)
// 	double eplison = 1e-3;
// 	vector<int> samplePtIDs;
// 	vector<Vector2d> testPtNormals;
// 	for (int i = 0; i < V_ptsOnXYPlane.rows(); ++i)
// 	{
// 		Eigen::Vector2d this_NV = Eigen::Vector2d(V_nor_ptsOnXYPlane(i, 0) - V_ptsOnXYPlane(i, 0),
// 												  V_nor_ptsOnXYPlane(i, 1) - V_ptsOnXYPlane(i, 1));
// 		testPtNormals.push_back(this_NV.normalized());
// 	}

// 	error = scf.FitCurveByFarSampling_normal(testPoints, testPtNormals, curve, numContrlPts, maxIterNum, smoothWeight1, smoothWeight2, eplison, samplePtIDs); //  this error is based on the b-spline curve
// 	// std::cout << "similarity (error) = " << error << std::endl;
// 	// ==============================================================================================================

// 	// map the best-fit 2D spline curve back to 3D plane
// 	// ==============================================================================================================
// 	// retrieve ctrl pts and pts from the b-spline curve
// 	std::vector<Eigen::Vector2d> bSplineCtrlPts = curve.getControls();
// 	std::vector<Eigen::Vector2d> bSplinePts = curve.getSamples();

// 	Eigen::MatrixXd bSplinePtsMatrix(bSplinePts.size(), 3);
// 	for (size_t i = 0; i < bSplinePts.size(); ++i)
// 	{
// 		bSplinePtsMatrix.block<1, 2>(i, 0) = bSplinePts[i].transpose();
// 		bSplinePtsMatrix(i, 2) = 0;
// 	}
// 	Eigen::MatrixXd bSplinePtsOnSpatialPlane = scf.TransformPointsToGlobalSystem(bSplinePtsMatrix, pointP, AxisVector);

// 	Eigen::MatrixXd bSplineCtrlPtsMatrix(bSplineCtrlPts.size(), 3);
// 	for (size_t i = 0; i < bSplineCtrlPts.size(); ++i)
// 	{
// 		bSplineCtrlPtsMatrix.block<1, 2>(i, 0) = bSplineCtrlPts[i].transpose();
// 		bSplineCtrlPtsMatrix(i, 2) = 0;
// 	}
// 	Eigen::MatrixXd bSplineCtrlPtsOnSpatialPlane = scf.TransformPointsToGlobalSystem(bSplineCtrlPtsMatrix, pointP, AxisVector);

// 	// contruct the rotational patch from the axis and profile curve [initial patch]
// 	double minArcAngle, maxArcAngle;
// 	scf.ExtractArcRangle(V, minArcAngle, maxArcAngle, pointP, AxisVector); // get the max and min angle as the arc range
// 	// scf.createRotationalPatch(bSplinePtsOnSpatialPlane, pointP, AxisVector, minArcAngle, maxArcAngle, V_RP_ini, F_RP_ini, 50, 50);
// 	// std::cout << "size of the visulization mesh " << V_RP.rows() << std::endl;
// 	// rescale the patch back to the original size
// 	// pointP *= 1.0 / scaleFactor;
// 	// V *= 1.0 / scaleFactor;
// 	// V_RP *= 1.0 / scaleFactor;
// 	// ==============================================================================================================

// 	// take the axis and the profile curve as the starting point,
// 	// further minimize the squared distances to align the rotational patch with the mesh
// 	// ==============================================================================================================
// 	// get the boundaries and corners from the quad-meshPatch
// 	std::vector<Eigen::Vector3d> patchCorners;
// 	scf.getSortedBoundariesAndCorners(V, F, bSplinePtsOnSpatialPlane, pointP, AxisVector, minArcAngle, maxArcAngle, sortedMeshCorners, sortedMeshBoundaries, patchCorners);

// 	// get initial control points from the profile curve and arc
// 	std::vector<Eigen::Vector3d> iniCtrlPts_profCurve;
// 	for (int i = 0; i < bSplineCtrlPtsOnSpatialPlane.rows(); i++)
// 	{
// 		iniCtrlPts_profCurve.push_back(scf.rotatePointAroundAxis(bSplineCtrlPtsOnSpatialPlane.row(i), AxisVector, minArcAngle, pointP));
// 	}
// 	std::vector<Eigen::Vector3d> iniCtrlPts_arc;
// 	iniCtrlPts_arc.push_back(scf.rotatePointAroundAxis(patchCorners[0], AxisVector, 0, pointP));
// 	iniCtrlPts_arc.push_back(scf.rotatePointAroundAxis(patchCorners[0], AxisVector, (maxArcAngle - minArcAngle) / 2.0, pointP));
// 	iniCtrlPts_arc.push_back(scf.rotatePointAroundAxis(patchCorners[0], AxisVector, maxArcAngle - minArcAngle, pointP));

// 	// get initial design variables from control points
// 	std::vector<double> allCtrlPts;
// 	for (int i = 0; i < 8; i++)
// 	{
// 		allCtrlPts.push_back(iniCtrlPts_profCurve[i].x());
// 		allCtrlPts.push_back(iniCtrlPts_profCurve[i].y());
// 		allCtrlPts.push_back(iniCtrlPts_profCurve[i].z());
// 	}
// 	for (int i = 0; i < 3; i++)
// 	{
// 		allCtrlPts.push_back(iniCtrlPts_arc[i].x());
// 		allCtrlPts.push_back(iniCtrlPts_arc[i].y());
// 		allCtrlPts.push_back(iniCtrlPts_arc[i].z());
// 	}

// 	// optimization (alglib)
// 	// ==============================================================================================================
// 	alglib::real_1d_array x;
// 	x.setlength(allCtrlPts.size());
// 	for (size_t i = 0; i < allCtrlPts.size(); ++i)
// 	{
// 		x[i] = allCtrlPts[i];
// 	}
// 	error = optimization(x);
// 	// ==============================================================================================================

// 	// get new ctrl points and the new rotaional patch from the optimized design variables
// 	// ==============================================================================================================
// 	std::vector<Eigen::Vector3d> ctrlPts_opt_profile, ctrlPts_opt_arc;
// 	for (int i = 0; i < 11; i++)
// 	{
// 		if (i < 8)
// 		{
// 			ctrlPts_opt_profile.push_back(Eigen::Vector3d(x[3 * i], x[3 * i + 1], x[3 * i + 2]));
// 		}
// 		else
// 		{
// 			ctrlPts_opt_arc.push_back(Eigen::Vector3d(x[3 * i], x[3 * i + 1], x[3 * i + 2]));
// 		}
// 	}

// 	// for the visualization of the new control points
// 	// testPts1.resize(8, 3);
// 	// for (int i = 0; i < testPts1.rows(); i++) {testPts1.row(i) = ctrlPts_opt_profile[i];}
// 	// testPts2.resize(3, 3);
// 	// for (int i = 0; i < testPts2.rows(); i++) {
// 	// testPts2.row(i) = ctrlPts_opt_arc[i];}

// 	// contruct the new rotational patch from the optimized control points
// 	Eigen::Vector3d P1(x[24], x[25], x[26]);
// 	Eigen::Vector3d P2(x[27], x[28], x[29]);
// 	Eigen::Vector3d P3(x[30], x[31], x[32]);
// 	Eigen::Vector3d AC = P3 - P1;
// 	Eigen::Vector3d AB = P2 - P1;
// 	Eigen::Vector3d normalV = AB.cross(AC);
// 	Eigen::Vector3d toCircumsphereCenter = (normalV.cross(AB) * AC.squaredNorm() + AC.cross(normalV) * AB.squaredNorm()) * pow(normalV.squaredNorm(), -1) * 0.5;
// 	Eigen::Vector3d center = P1 + toCircumsphereCenter;
// 	double arcAngle = acos((center - P1).dot(center - P3) * pow((center - P1).squaredNorm(), -0.5) * pow((center - P3).squaredNorm(), -0.5));
// 	scf.ExtractArcRangle(V, minArcAngle, maxArcAngle, pointP, AxisVector); // get the max and min angle as the arc range
// 	Eigen::MatrixXd bSplinePtsOnSpatialPlane_opt(100, 3);
// 	for (int i = 0; i < bSplinePtsOnSpatialPlane_opt.rows(); i++)
// 	{
// 		bSplinePtsOnSpatialPlane_opt.row(i) = scf.calculateBSplinePoint(ctrlPts_opt_profile, i * 5.0 / (double)(bSplinePtsOnSpatialPlane_opt.rows() - 1));
// 		// cout << " t = " << i * 5.0 / (double)(bSplinePtsOnSpatialPlane_opt.rows() - 1) << endl;
// 	}
// 	// test3 = bSplinePtsOnSpatialPlane_opt;
// 	//scf.createRotationalPatch(bSplinePtsOnSpatialPlane_opt, center, normalV, 0, arcAngle, V_RP, F_RP, 50, 50);
// 	scf.createRotationalPatch(bSplinePtsOnSpatialPlane_opt, center, normalV, 0, arcAngle, V_RP, F_RP, 10, 10);

// 	optimizedAxisVector = normalV.normalized();
// 	Eigen::Vector3d meanV;
// 	for (int i = 0; i < V.rows(); i++)
// 	{
// 		meanV += V.row(i);
// 	}
// 	meanV /= (double)V.rows();
// 	Eigen::Vector3d vv1 = meanV - center;
// 	Eigen::Vector3d vv2 = vv1.dot(optimizedAxisVector) * (AxisVector);
// 	optimizedPointP = center + vv2;
// 	// ==============================================================================================================
// }

#include "stdafx.h"
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include "optimization.h"
using namespace alglib;

// for autodiff
#include "badiff.h"
using namespace fadbad;

// main part
#include <spline_curve_fitting.h>
#include <Eigen/Dense>
#include <igl/AABB.h>
// #include <igl/read_triangle_mesh.h>
// #include <igl/per_vertex_normals.h>
// #include <igl/opengl/glfw/Viewer.h>


// NEW: the prints of each fit (iterations, errors of the two axes), off by
// default
inline bool RotFitVerbose = false;

class rotPatch {
public:

	rotPatch() {}

	struct AdditionalParamsForGrad {
		int numSampleU;
		int numSampleV;
		Eigen::MatrixXd V;
		Eigen::MatrixXi F;
		std::vector<Eigen::Vector3d> sortedMeshCorners;
		std::vector < std::vector<Eigen::Vector3d> > sortedMeshBoundaries;
		double optError;
		// NEW: tree of the mesh built once per fit (before each closest point
		// query built its own tree, at each evaluation of the function)
		igl::AABB<Eigen::MatrixXd, 3> Tree;
	};

	static void function_grad(
		const real_1d_array& x, //initial value of the design variables
		double& func,  // obj function value
		real_1d_array& grad, // gradient
		void* ptr
	)
	{
		// the function for calculating the obj function value and gradient

		SplineCurveFitting scf;
		// ========================== subgoal 1: closeness ================================

		// Cast ptr to your structure
		AdditionalParamsForGrad* params = reinterpret_cast<AdditionalParamsForGrad*>(ptr);

		// division density
		int uDivisions = params->numSampleU - 1;
		int vDivisions = params->numSampleV - 1;
		// Eigen::MatrixXd V = params->V;
		// Eigen::MatrixXi F = params->F;
		// std::vector<Eigen::Vector3d> sortedMeshCorners = params->sortedMeshCorners;
		// std::vector < std::vector<Eigen::Vector3d> > sortedMeshBoundaries = params->sortedMeshBoundaries;
		// (NEW: references, no copy of the mesh at each evaluation)
		const Eigen::MatrixXd &V = params->V;
		const Eigen::MatrixXi &F = params->F;
		const std::vector<Eigen::Vector3d> &sortedMeshCorners = params->sortedMeshCorners;
		const std::vector < std::vector<Eigen::Vector3d> > &sortedMeshBoundaries = params->sortedMeshBoundaries;

		double func_closeness = 0.0;
		std::vector<double> grad_closeness(x.length(), 0.0);

		//get initial control points from the x
		// x contains 11 vertices.first 8 -- > the profile curve, last three-- > arc
		std::vector<Eigen::Vector3d> controlPoints;
		std::vector<Eigen::Vector3d> controlPoints_profile;
		std::vector<Eigen::Vector3d> controlPoints_arc;
		for (int i = 0; i < x.length(); i += 3) {
			// cout << "x = " << x[i] << "; " << x[i + 1] << "; " << x[i + 2] << "; " << endl;
			controlPoints.push_back(Eigen::Vector3d(x[i], x[i + 1], x[i + 2]));
			if (i < x.length() - 9) { controlPoints_profile.push_back(Eigen::Vector3d(x[i], x[i + 1], x[i + 2])); }
			else { controlPoints_arc.push_back(Eigen::Vector3d(x[i], x[i + 1], x[i + 2])); }
		}


		// auto segmentPoints = divideCurveEqually(controlPoints_profile, vDivisions); // divide the b-spline curve by length

		// find the closest point
		for (int i = 0; i <= uDivisions; i++) {
			for (int j = 0; j <= vDivisions; j++) {

				// get the current point form its (u,v)
				double u = i / (double)uDivisions;
				double v = j / (double)vDivisions * (double)(controlPoints_profile.size() - 3); // v is from 0 to number of segments of the b-spline curve
				// cout << " u = " << u << " ; v = " << v << endl << endl;

				// get the test point
				Eigen::Vector3d P1(controlPoints_arc[0]);
				Eigen::Vector3d P2(controlPoints_arc[1]);
				Eigen::Vector3d P3(controlPoints_arc[2]);
				Eigen::Vector3d AC = P3 - P1;
				Eigen::Vector3d AB = P2 - P1;
				Eigen::Vector3d normalV = AB.cross(AC);
				Eigen::Vector3d toCircumsphereCenter = (normalV.cross(AB) * AC.squaredNorm() + AC.cross(normalV) * AB.squaredNorm()) * pow(normalV.squaredNorm(), -1) * 0.5;
				Eigen::Vector3d center = P1 + toCircumsphereCenter;
				double arcAngle = acos((center - P1).dot(center - P3) * pow((center - P1).squaredNorm(), -0.5) * pow((center - P3).squaredNorm(), -0.5));
				double angle = arcAngle * u;
				Eigen::Vector3d bsplinepoint = scf.calculateBSplinePoint(controlPoints_profile, v);
				Eigen::Vector3d vectorFromCenterToPoint = bsplinepoint - center;
				Eigen::Vector3d rotationAxis = AB.cross(AC) * pow(AB.cross(AC).squaredNorm(), -0.5);
				Eigen::Vector3d crossProduct = rotationAxis.cross(vectorFromCenterToPoint);
				double dotProduct = rotationAxis.dot(vectorFromCenterToPoint);
				Eigen::Vector3d thisPt = center + vectorFromCenterToPoint * cos(angle) + crossProduct * sin(angle) + rotationAxis * dotProduct * (1 - cos(angle));

				// cout << " bsplinepoint = " << bsplinepoint.x() << " " << bsplinepoint.y() << " " << bsplinepoint.z() << endl;
				// cout << "P1 = " << P1.x() << " " << P1.y() << " " << P1.z() << endl;
				// cout << "this point 1 = " << thisPt.x() << " " << thisPt.y() << " " << thisPt.z() << endl;

				// get the closest point
				Eigen::Vector3d ptOnTarBrep;
				if (i == 0)
				{
					if (j == 0) { ptOnTarBrep = sortedMeshCorners[0]; }
					else if (j == vDivisions) { ptOnTarBrep = sortedMeshCorners[3]; }
					else { ptOnTarBrep = scf.closestPointToPolyline(thisPt, sortedMeshBoundaries[3]); }
				}
				else if (i == uDivisions)
				{
					if (j == 0) { ptOnTarBrep = sortedMeshCorners[1]; }
					else if (j == vDivisions) { ptOnTarBrep = sortedMeshCorners[2]; }
					else { ptOnTarBrep = scf.closestPointToPolyline(thisPt, sortedMeshBoundaries[1]); }
				}
				else if (j == 0) { ptOnTarBrep = scf.closestPointToPolyline(thisPt, sortedMeshBoundaries[0]); }
				else if (j == vDivisions) { ptOnTarBrep = scf.closestPointToPolyline(thisPt, sortedMeshBoundaries[2]); }
				else {
					Eigen::VectorXd sqrD; // Squared distances from P to the mesh
					Eigen::VectorXi I;    // Indices of the closest triangle face for each point in P
					Eigen::MatrixXd thisPt_matrix = thisPt.transpose();
					Eigen::MatrixXd ptOnTarBrep_matrix(1, 3);
					// cout << "this point = " << thisPt.transpose() << endl;
					// igl::point_mesh_squared_distance(thisPt_matrix, V, F, sqrD, I, ptOnTarBrep_matrix);
					// (NEW: same query on the tree built once)
					params->Tree.squared_distance(V, F, thisPt_matrix, sqrD, I, ptOnTarBrep_matrix);
					ptOnTarBrep = ptOnTarBrep_matrix.row(0);
				}

				// if(times == 0){ allTestPts.push_back(thisPt); allTarPts.push_back(ptOnTarBrep);  }

				//allTestPts.push_back(thisPt);
				//allTarPts.push_back(ptOnTarBrep);

				// formulate the function
				B<double> Bu, Bv, Bf;
				std::vector<B<double>> BthisPt;
				std::vector<B<double>> BtarPt;
				std::vector<B<double>> Bcontrlpts; // 8 profile + 3 arc

				// initialization
				Bu = u;
				Bv = v;
				BtarPt = { ptOnTarBrep.x(), ptOnTarBrep.y(), ptOnTarBrep.z() };
				for (int i = 0; i < x.length(); i++) { Bcontrlpts.push_back(x[i]); }

				// cout << "this distance  = " << (thisPt-ptOnTarBrep).squaredNorm() << endl;
				// Calculate function after initializing differentiation
				Bf = scf.objFunc_closeness(Bcontrlpts, Bu, Bv, BtarPt);
				Bf.diff(0, 1);

				// Calculate gradients with respect to the control points
				for (int k = 0; k < Bcontrlpts.size(); k++) { grad_closeness[k] += Bcontrlpts[k].d(0); }

				// Objective function value
				func_closeness += Bf.x();
				// cout << "funcValue = " << funcValue << " ; Bf.x() = " << Bf.x() << endl;
			}
		}
		// =============================================================================

		// ======================= subgoal 2: smoothness ================================
		// minimize the integral of first order derivative and second order derivative
		// formulate the function
		B<double> Bf_smooth;
		std::vector<B<double>> Bcontrlpts_profile;
		for (int i = 0; i < x.length() - 9; i++) { Bcontrlpts_profile.push_back(x[i]); }
		Bf_smooth = scf.objFunc_smoothness(Bcontrlpts_profile);
		Bf_smooth.diff(0, 1);

		// Calculate gradients with respect to the control points
		std::vector<double> grad_smoothness(x.length(), 0.0);
		for (int k = 0; k < Bcontrlpts_profile.size(); k++) { grad_smoothness[k] += Bcontrlpts_profile[k].d(0); }
		double func_smoothness = Bf_smooth.x();
		// =============================================================================

		// ======================= sum up all subgoals ================================
		// cout << " iteration " << iter << ";  func_closeness = " << func_closeness << ";  func_smoothness = " << func_smoothness << endl;
		// iter++;

		// final objective fun and gradient
		double w_smoothness = 0.1;
		func = func_closeness + func_smoothness * w_smoothness;
		for (size_t i = 0; i < grad_closeness.size(); ++i) { grad[i] = grad_closeness[i] + grad_smoothness[i] * w_smoothness; }
		// =============================================================================

		params->optError = func_closeness;
		// cout << "func_closeness = " << params->optError << endl;
	}
	

	void getArcFrom3Pts(Eigen::Vector3d& P1, Eigen::Vector3d& P2, Eigen::Vector3d& P3, Eigen::Vector3d& center, Eigen::Vector3d& axis)
	{
		Eigen::Vector3d AC = P3 - P1;
		Eigen::Vector3d AB = P2 - P1;
		Eigen::Vector3d normalV = AB.cross(AC);
		Eigen::Vector3d toCircumsphereCenter = (normalV.cross(AB) * AC.squaredNorm() + AC.cross(normalV) * AB.squaredNorm()) * pow(normalV.squaredNorm(), -1) * 0.5;
		center = P1 + toCircumsphereCenter;
		double arcAngle = acos((center - P1).dot(center - P3) * pow((center - P1).squaredNorm(), -0.5) * pow((center - P3).squaredNorm(), -0.5));
		axis = (AB.cross(AC)).normalized();
	}

	double optimization(
		real_1d_array& x,
		AdditionalParamsForGrad& params
	) {
		double epsg = 0; // gradient based
		double epsf = 1e-4; // obj func value
		double epsx = 1e-4; // step length based
		ae_int_t maxits = 50; // max iteration number

		minlbfgsstate state;
		minlbfgscreate(x.length(), x, state);
		minlbfgssetcond(state, epsg, epsf, epsx, maxits);
		// minlbfgssetscale(state, s);
		minlbfgsreport rep;
		alglib::minlbfgsoptimize(state, function_grad, NULL, &params);
		minlbfgsresults(state, x, rep);

		// cout << "iteration number = " << rep.iterationscount << endl;
		if (RotFitVerbose)
			cout << "iteration number = " << rep.iterationscount << endl;
		// cout << "NFEV  number = " << rep.nfev << endl;
		// cout << "TerminationType  = " << rep.terminationtype << endl;
		return (params.optError) / (double)(params.numSampleU * params.numSampleV);
	}

	Eigen::Vector3d getMidpoint(const std::vector<Eigen::Vector3d>& points) {
		Eigen::Vector3d midpoint = Eigen::Vector3d::Zero(); // Initialize the midpoint vector to zero

		if (points.empty()) {
			return midpoint; // Return zero vector if the input vector is empty
		}

		// Accumulate all points
		for (const auto& point : points) {
			midpoint += point;
		}

		// Divide by the number of points to get the midpoint
		midpoint /= points.size();

		return midpoint;
	}

	Eigen::Vector3d getClosestPoint(
		const Eigen::Vector3d& testPoint,
		const Eigen::MatrixXd& V,
		const Eigen::MatrixXi& F
	) {
		Eigen::MatrixXd P(1, 3); // Matrix to hold the test point
		P.row(0) = testPoint.transpose();

		Eigen::VectorXd sqrD; // Vector to store squared distances
		Eigen::VectorXi I; // Vector to store face indices of closest points
		Eigen::MatrixXd C; // Matrix to store closest points

		// Compute the closest points
		igl::point_mesh_squared_distance(P, V, F, sqrD, I, C);

		return C.row(0); // Return the closest point
	}


	void getRotPatchFromAxis(
		const Eigen::MatrixXd& V, // input: mesh vertices
		const Eigen::MatrixXi& F, // input: mesh faces
		const Eigen::Vector3d& pointP, // input: axis anchor point
		const Eigen::Vector3d& AxisVector, //input: axis direction vector
		const int& numContrlPts /* = 8 */, // number of contrl poinst for b-spline curve
		Eigen::MatrixXd& V_RP, // output: vertices of the rotational patch
		Eigen::MatrixXi& F_RP, // output: faces of the rotational patch
		std::vector<double>& allCtrlPts, // output: control points of the profile curve and arc
		std::vector <Eigen::Vector3d>& patchCorners // output: patch corners
	)
	{
		SplineCurveFitting scf;

		// finds best-fit axis
		// ==============================================================================================================
		// scf.getMinAxis(V, F, N, pointP, AxisVector, maxminEigenValues);
		/* std::cout << "the max eigen : " << maxminEigenValues[0] << std::endl;
		 std::cout << "the min eigen : " << maxminEigenValues[1] << std::endl;
		 std::cout << "the max/min eigen : " << maxminEigenValues[2] << std::endl;*/
		 // ==============================================================================================================


		 // use a half-plane to collect spatial points
		 // ==============================================================================================================
		Eigen::MatrixXd V_projectedPts = scf.CalculateProjectedPoints(V, F, pointP, AxisVector);
		Eigen::MatrixXd V_N; // vertex normal
		igl::per_vertex_normals(V, F, V_N);
		Eigen::MatrixXd V_normal(V.rows(), 3);
		for (int i = 0; i < V.rows(); i++) { V_normal.row(i) = V.row(i) + 0.01 * V_N.row(i); }
		Eigen::MatrixXd V_nor_projPts = scf.CalculateProjectedPoints(V_normal, F, pointP, AxisVector);
		// ==============================================================================================================


		// project the collected vertices to XY plane
		// ==============================================================================================================
		Eigen::MatrixXd V_ptsOnXYPlane = scf.TransformPointsToLocalSystem(V_projectedPts, pointP, AxisVector);
		Eigen::MatrixXd V_nor_ptsOnXYPlane = scf.TransformPointsToLocalSystem(V_nor_projPts, pointP, AxisVector);
		std::vector<Eigen::Vector2d> testPoints;
		for (int i = 0; i < V_ptsOnXYPlane.rows(); ++i) {
			testPoints.push_back(Eigen::Vector2d(V_ptsOnXYPlane(i, 0), V_ptsOnXYPlane(i, 1)));
		}
		// ==============================================================================================================


		// find the best-fit b-spline curve on XY plane
		// ==============================================================================================================
		CubicBSplineCurve curve(0.002); // store the derived b-spline curve
		int maxIterNum = 10;
		double smoothWeight1 = 1e-2; // minimize the integral of P''(t)
		double smoothWeight2 = 1e-2; // minimize the integral of P'(t)
		double eplison = 1e-5;
		vector<int> samplePtIDs;
		vector<Vector2d> testPtNormals;
		for (int i = 0; i < V_ptsOnXYPlane.rows(); ++i) {
			Eigen::Vector2d this_NV = Eigen::Vector2d(V_nor_ptsOnXYPlane(i, 0) - V_ptsOnXYPlane(i, 0),
				V_nor_ptsOnXYPlane(i, 1) - V_ptsOnXYPlane(i, 1));
			testPtNormals.push_back(this_NV.normalized());
		}
		scf.FitCurveByFarSampling_normal(testPoints, testPtNormals, curve, numContrlPts, maxIterNum, smoothWeight1, smoothWeight2, eplison, samplePtIDs);
		// ==============================================================================================================


		// map the best-fit 2D spline curve back to 3D plane
		// ==============================================================================================================
		std::vector<Eigen::Vector2d> bSplineCtrlPts = curve.getControls(); // b-spline curve pts
		std::vector<Eigen::Vector2d> bSplinePts = curve.getSamples(); // b-spline curve ctrl pts
		Eigen::MatrixXd bSplinePtsMatrix(bSplinePts.size(), 3);
		for (size_t i = 0; i < bSplinePts.size(); ++i) {
			bSplinePtsMatrix.block<1, 2>(i, 0) = bSplinePts[i].transpose();
			bSplinePtsMatrix(i, 2) = 0;
		}
		Eigen::MatrixXd bSplinePtsOnSpatialPlane = scf.TransformPointsToGlobalSystem(bSplinePtsMatrix, pointP, AxisVector);

		Eigen::MatrixXd bSplineCtrlPtsMatrix(bSplineCtrlPts.size(), 3);
		for (size_t i = 0; i < bSplineCtrlPts.size(); ++i) {
			bSplineCtrlPtsMatrix.block<1, 2>(i, 0) = bSplineCtrlPts[i].transpose();
			bSplineCtrlPtsMatrix(i, 2) = 0;
		}
		Eigen::MatrixXd bSplineCtrlPtsOnSpatialPlane = scf.TransformPointsToGlobalSystem(bSplineCtrlPtsMatrix, pointP, AxisVector);
		// ==============================================================================================================



		// contruct the rotational patch from the axis and profile curve [initial patch]
		// ==============================================================================================================
		double minArcAngle, maxArcAngle;
		scf.ExtractArcRangle(V, minArcAngle, maxArcAngle, pointP, AxisVector); // get the max and min angle as the arc range
		scf.createRotationalPatch(bSplinePtsOnSpatialPlane, pointP, AxisVector, minArcAngle, maxArcAngle, V_RP, F_RP, 50, 50);
		// ==============================================================================================================



		// get the corners of the rotational patch
		// ==============================================================================================================
		patchCorners.push_back(scf.rotatePointAroundAxis(bSplinePtsOnSpatialPlane.row(0), AxisVector, minArcAngle, pointP));
		patchCorners.push_back(scf.rotatePointAroundAxis(bSplinePtsOnSpatialPlane.row(0), AxisVector, maxArcAngle, pointP));
		patchCorners.push_back(scf.rotatePointAroundAxis(bSplinePtsOnSpatialPlane.row(bSplinePtsOnSpatialPlane.rows() - 1), AxisVector, maxArcAngle, pointP));
		patchCorners.push_back(scf.rotatePointAroundAxis(bSplinePtsOnSpatialPlane.row(bSplinePtsOnSpatialPlane.rows() - 1), AxisVector, minArcAngle, pointP));
		// ==============================================================================================================



		// get control points from the b-spline curve and arc
		// ==============================================================================================================
		std::vector <Eigen::Vector3d> iniCtrlPts_profCurve;
		for (int i = 0; i < bSplineCtrlPtsOnSpatialPlane.rows(); i++) {
			iniCtrlPts_profCurve.push_back(scf.rotatePointAroundAxis(bSplineCtrlPtsOnSpatialPlane.row(i), AxisVector, minArcAngle, pointP));
		}
		std::vector <Eigen::Vector3d> iniCtrlPts_arc;
		iniCtrlPts_arc.push_back(scf.rotatePointAroundAxis(patchCorners[0], AxisVector, 0, pointP));
		iniCtrlPts_arc.push_back(scf.rotatePointAroundAxis(patchCorners[0], AxisVector, (maxArcAngle - minArcAngle) / 2.0, pointP));
		iniCtrlPts_arc.push_back(scf.rotatePointAroundAxis(patchCorners[0], AxisVector, maxArcAngle - minArcAngle, pointP));

		// get initial design variables from control points

		for (int i = 0; i < numContrlPts; i++) {
			allCtrlPts.push_back(iniCtrlPts_profCurve[i].x());
			allCtrlPts.push_back(iniCtrlPts_profCurve[i].y());
			allCtrlPts.push_back(iniCtrlPts_profCurve[i].z());
		}
		for (int i = 0; i < 3; i++) {
			allCtrlPts.push_back(iniCtrlPts_arc[i].x());
			allCtrlPts.push_back(iniCtrlPts_arc[i].y());
			allCtrlPts.push_back(iniCtrlPts_arc[i].z());
		}
		// ==============================================================================================================
	}

	// fit a mesh with a rotational patch
	void convMeshToRotPatch(
		const Eigen::MatrixXd& V, // input: mesh vertices
		const Eigen::MatrixXi& F, // input: mesh faces
		const int& numContrlPts /* = 8 */, // input: number of control points for the b-spline curve
		const int& numSampleU /* = 6 */, // number of sample pts in u (arc)
		const int& numSampleV /* = 6 */, // number of sample pts in v (bspline)
		Eigen::Vector3d& optimizedPointP, // output: optimized axis anchor point
		Eigen::Vector3d& optimizedAxisVector, //output: optimized axis direction vector
		double& error, // output, the approximation error
		Eigen::MatrixXd& V_RP, // output: vertices of the rotational patch
		Eigen::MatrixXi& F_RP // output: faces of the rotational patch
	)
	{
		SplineCurveFitting scf; // use the functions in "spline_curve_fitting.h"
		// double scaleFactor = 0.0;
		// scf.unitizeMeshBoundingBox(V, F, scaleFactor); // unitize the mesh
		Eigen::MatrixXd N; //mesh normals
		igl::per_face_normals(V, F, N);


		// get mesh boundaries
		// ==============================================================================================================
		std::vector <int> cornerIds;
		std::vector<std::vector<Eigen::Vector3d>> meshBoundaries = scf.SplitMeshBoundary(V, F, cornerIds);
		std::vector <Eigen::Vector3d> meshCorners;
		for (int i = 0; i < 4; i++) { meshCorners.push_back(meshBoundaries[i][0]); }
		// ==============================================================================================================



		// ======== for optimization =========
		AdditionalParamsForGrad params;
		params.numSampleU = numSampleU;
		params.numSampleV = numSampleV;
		params.V = V;
		params.F = F;
		params.Tree.init(params.V, params.F);
		// ===================================



		// input axis 1 and optimize
		// ==============================================================================================================
		Eigen::Vector3d p11 = getMidpoint(meshBoundaries[0]);
		Eigen::Vector3d p13 = getMidpoint(meshBoundaries[2]);
		Eigen::Vector3d p12 = getClosestPoint((p11 + p13) / 2.0, V, F);
		Eigen::Vector3d pointP1, AxisVector1;
		getArcFrom3Pts(p11, p12, p13, pointP1, AxisVector1);

		std::vector<double> allCtrlPts1;
		std::vector <Eigen::Vector3d> patchCorners1;
		Eigen::MatrixXd V_RP1;
		Eigen::MatrixXi F_RP1;
		getRotPatchFromAxis(V, F, pointP1, AxisVector1, numContrlPts, V_RP1, F_RP1, allCtrlPts1, patchCorners1);

		std::vector<Eigen::Vector3d> sortedMeshCorners;
		std::vector < std::vector<Eigen::Vector3d> > sortedMeshBoundaries;
		scf.getSortedBoundariesAndCorners(V, F, patchCorners1, sortedMeshCorners, sortedMeshBoundaries);
		params.sortedMeshBoundaries = sortedMeshBoundaries;
		params.sortedMeshCorners = sortedMeshCorners;
		alglib::real_1d_array x1;
		x1.setlength(allCtrlPts1.size());
		for (size_t i = 0; i < allCtrlPts1.size(); ++i) { x1[i] = allCtrlPts1[i]; }
		double error1 = optimization(x1, params);
		// ==============================================================================================================


		// input axis 2 and optimize
		// ==============================================================================================================
		Eigen::Vector3d p21 = getMidpoint(meshBoundaries[1]);
		Eigen::Vector3d p23 = getMidpoint(meshBoundaries[3]);
		Eigen::Vector3d p22 = getClosestPoint((p21 + p23) / 2.0, V, F);
		Eigen::Vector3d pointP2, AxisVector2;
		getArcFrom3Pts(p21, p22, p23, pointP2, AxisVector2);

		std::vector<double> allCtrlPts2;
		std::vector <Eigen::Vector3d> patchCorners2;
		Eigen::MatrixXd V_RP2;
		Eigen::MatrixXi F_RP2;
		getRotPatchFromAxis(V, F, pointP2, AxisVector2, numContrlPts, V_RP2, F_RP2, allCtrlPts2, patchCorners2);

		scf.getSortedBoundariesAndCorners(V, F, patchCorners2, sortedMeshCorners, sortedMeshBoundaries);
		params.sortedMeshBoundaries = sortedMeshBoundaries;
		params.sortedMeshCorners = sortedMeshCorners;
		alglib::real_1d_array x2;
		x2.setlength(allCtrlPts2.size());
		for (size_t i = 0; i < allCtrlPts2.size(); ++i) { x2[i] = allCtrlPts2[i]; }
		double error2 = optimization(x2, params);
		// ==============================================================================================================



		// select the one with lower error as the final outcome
		// ==============================================================================================================
		alglib::real_1d_array x;
		if (error1 <= error2) { x = x1; error = error1; }
		else { x = x2; error = error2; }
		// cout << "error 1 = " << error1 << " error2 = " << error2 << endl;
		if (RotFitVerbose)
			cout << "error 1 = " << error1 << " error2 = " << error2 << endl;
		// ==============================================================================================================



		// get new ctrl points and the new rotaional patch from the optimized design variables
		// ==============================================================================================================
		std::vector<Eigen::Vector3d> ctrlPts_opt_profile, ctrlPts_opt_arc;
		for (int i = 0; i < numContrlPts + 3; i++) {
			if (i < numContrlPts) { ctrlPts_opt_profile.push_back(Eigen::Vector3d(x[3 * i], x[3 * i + 1], x[3 * i + 2])); }
			else { ctrlPts_opt_arc.push_back(Eigen::Vector3d(x[3 * i], x[3 * i + 1], x[3 * i + 2])); }
		}

		// contruct the final rotational patch from the optimized control points	
		Eigen::Vector3d P1(x[numContrlPts * 3], x[numContrlPts * 3 + 1], x[numContrlPts * 3 + 2]);
		Eigen::Vector3d P2(x[numContrlPts * 3 + 3], x[numContrlPts * 3 + 4], x[numContrlPts * 3 + 5]);
		Eigen::Vector3d P3(x[numContrlPts * 3 + 6], x[numContrlPts * 3 + 7], x[numContrlPts * 3 + 8]);
		Eigen::Vector3d AC = P3 - P1;
		Eigen::Vector3d AB = P2 - P1;
		Eigen::Vector3d normalV = AB.cross(AC);
		Eigen::Vector3d toCircumsphereCenter = (normalV.cross(AB) * AC.squaredNorm() + AC.cross(normalV) * AB.squaredNorm()) * pow(normalV.squaredNorm(), -1) * 0.5;
		Eigen::Vector3d center = P1 + toCircumsphereCenter;
		double arcAngle = acos((center - P1).dot(center - P3) * pow((center - P1).squaredNorm(), -0.5) * pow((center - P3).squaredNorm(), -0.5));
		Eigen::MatrixXd bSplinePtsOnSpatialPlane_opt(100, 3);
		for (int i = 0; i < bSplinePtsOnSpatialPlane_opt.rows(); i++) {
			bSplinePtsOnSpatialPlane_opt.row(i) = scf.calculateBSplinePoint(ctrlPts_opt_profile, i * (numContrlPts - 3) / (double)(bSplinePtsOnSpatialPlane_opt.rows() - 1));
		}
		scf.createRotationalPatch(bSplinePtsOnSpatialPlane_opt, center, normalV, 0, arcAngle, V_RP, F_RP, 20, 20);

		optimizedAxisVector = normalV.normalized();
		// Eigen::Vector3d meanV;
		// (FIX: meanV was not initialized before the sum)
		Eigen::Vector3d meanV = Eigen::Vector3d::Zero();
		for (int i = 0; i < V.rows(); i++) { meanV += V.row(i); }
		meanV /= (double)V.rows();
		optimizedPointP = center + (meanV - center).dot(optimizedAxisVector) * optimizedAxisVector;
		// ==============================================================================================================
	}

};

// // public:
// //  fit a mesh with a rotational patch
// template <class ScalarType>
// void MeshToRotPatch(const std::vector<Geo::Point3<ScalarType>> &VertPos,
// 					const std::vector<std::vector<int>> &Faces,
// 					Geo::Point3<ScalarType> &pointP,
// 					Geo::Point3<ScalarType> &AxisVector,
// 					Geo::Point3<ScalarType> &maxminEigenValues,
// 					ScalarType &error,
// 					std::vector<Geo::Point3<ScalarType>> &VertRot,
// 					std::vector<std::vector<int>> &FacesRot)
// {

// 	optError = 0.0;
// 	allTestPts.clear();
// 	allTarPts.clear();
// 	sortedMeshCorners.clear();
// 	sortedMeshBoundaries.clear();
// 	V=Eigen::MatrixXd();
// 	F=Eigen::MatrixXi();
// 	N=Eigen::MatrixXd();

// 	std::vector<Geo::Point3<ScalarType>> FaceNormals, VertNormals;
// 	ComputeNormals(VertPos, Faces, FaceNormals, VertNormals);

// 	// Eigen::MatrixXi F;
// 	// Eigen::MatrixXd V;
// 	// Eigen::MatrixXd N;
// 	EigenInterface<ScalarType>::GetTriMeshData(VertPos, Faces, F, V);

// 	EigenInterface<ScalarType>::GetVertData(FaceNormals, N);

// 	Eigen::Vector3d Eig_pointP, Eig_AxisVector;
// 	Eigen::Vector3d optimizedPointP, optimizedAxisVector, Eig_maxminEigenValues;
// 	Eigen::MatrixXd V_RP; // output: vertices of the rotational patch
// 	Eigen::MatrixXi F_RP;

	

// 	convMeshToRotPatch(V, F, N, Eig_pointP, Eig_AxisVector,
// 					   optimizedPointP, optimizedAxisVector,
// 					   Eig_maxminEigenValues, error, V_RP, F_RP);
	
// 	//convMeshToRotPatch(V, F, N, pointP, AxisVector, optimizedPointP, optimizedAxisVector, maxminEigenValues, error, V_RP, F_RP);
	
// 	// convMeshToRotPatch(V, F, N, Eig_pointP, Eig_AxisVector,
// 	// 				   Eig_maxminEigenValues, error, V_RP, F_RP);

// 	EigenInterface<ScalarType>::GetTriMeshData(F_RP, V_RP, VertRot, FacesRot);

// 	pointP = EigenInterface<ScalarType>::ToPoint3(Eig_pointP);
// 	AxisVector = EigenInterface<ScalarType>::ToPoint3(Eig_AxisVector);
// 	maxminEigenValues = EigenInterface<ScalarType>::ToPoint3(Eig_maxminEigenValues);
// }


// public:
//  fit a mesh with a rotational patch
template <class ScalarType>
void MeshToRotPatch(const std::vector<Geo::Point3<ScalarType>> &VertPos,
					const std::vector<std::vector<int>> &Faces,
					Geo::Point3<ScalarType> &pointP,
					Geo::Point3<ScalarType> &AxisVector,
					ScalarType &error,
					std::vector<Geo::Point3<ScalarType>> &VertRot,
					std::vector<std::vector<int>> &FacesRot,
					int numCtrlPts = 6, int numSample =6 )
{

	std::vector<Geo::Point3<ScalarType>> FaceNormals, VertNormals;
	ComputeNormals(VertPos, Faces, FaceNormals, VertNormals);

	Eigen::MatrixXi F;
	Eigen::MatrixXd V;
	//Eigen::MatrixXd N;
	EigenInterface<ScalarType>::GetTriMeshData(VertPos, Faces, F, V);
	
	rotPatch myRotPtach;

	Eigen::MatrixXd V_RP;
	Eigen::MatrixXi F_RP;		
	Eigen::Vector3d optimizedPointP, optimizedAxisVector;
	//double error;
	int numSampleU = numSample;
	int numSampleV = numSample;
	myRotPtach.convMeshToRotPatch(V, F, numCtrlPts, numSampleU, numSampleV, optimizedPointP, optimizedAxisVector, error, V_RP, F_RP);
	
	
	EigenInterface<ScalarType>::GetTriMeshData(F_RP, V_RP, VertRot, FacesRot);

	pointP = EigenInterface<ScalarType>::ToPoint3(optimizedPointP);
	AxisVector = EigenInterface<ScalarType>::ToPoint3(optimizedAxisVector);
	//maxminEigenValues = EigenInterface<ScalarType>::ToPoint3(Eig_maxminEigenValues);
}

#endif
