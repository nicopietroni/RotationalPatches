#include "cubic_b_spline.h"
#include <igl/per_face_normals.h>
#include <igl/boundary_loop.h>
#include <igl/bounding_box_diagonal.h>
#include <igl/point_mesh_squared_distance.h>

// for autodiff
#include "badiff.h"
using namespace fadbad;

#define TEMP_PI       3.14159265358979323846

// A implementation of paper: 
// "Fitting B-Spline Curve to Point Clouds by Curvature-Based Squared Distance Minimization"
// based on the source codes from:
/********************************************************************
	created:	 2009/07/23
	created:	 23:7:2009   19:13
	file base:	 spline_fitting.h
	author:		 Zheng Qian
    contact:     qian.zheng@siat.ac.cn
    affiliation: Shenzhen Institute of Advanced Technology
	
	purpose:	 cubic spline curve fitting a set of 2d points
	             This is an implementation of this paper: 
				 http://www.geometrie.tuwien.ac.at/ig/sn/2006/wpl_curves_06/wpl_curves_06.html
*********************************************************************/

// The modified functions are extended with 'openCurve'.

typedef enum { RECT_INIT, SPHERE_INIT } EInitType;

class  SplineCurveFitting
{
public:

	SplineCurveFitting(void){}
	~SplineCurveFitting(void){}

	//////////////////////////////////////////////////////////////////////////
	// Fitting B-Spline Curves to Point Clouds 
	// refer : Fitting B-Spline Curve to Point Clouds by Curvature-Based Squared Distance Minimization
	// controlNum: the number of control points
	// alpha:      the coefficient of curvature constraint
	// beta:       the coefficient of curve length constraint
	// maxIterNum: the maximum of iteration
	// eplison:    the threshold of ending iteration
	//////////////////////////////////////////////////////////////////////////

	Eigen::Matrix4d buildTransformMatrix(
		const Eigen::Vector3d& a,
		const Eigen::Vector3d& b,
		const Eigen::Vector3d& c,
		const Eigen::Vector3d& o) {
		// a, b, c - the local x, y, z vectors
		// o - local origin
		// O - global origin

		// Create the rotation matrix using vectors a, b, c
		Eigen::Matrix3d R;
		R.col(0) = a;
		R.col(1) = b;
		R.col(2) = c;

		// Create the translation vector (O - o)
		Eigen::Vector3d translation = Eigen::Vector3d::Zero() - o;

		// Extend the rotation matrix to a 4x4 matrix
		Eigen::Matrix4d R_ext = Eigen::Matrix4d::Identity();
		R_ext.block<3, 3>(0, 0) = R;

		// Set the last column for translation (and homogeneous coordinate)
		R_ext.col(3) << translation(0), translation(1), translation(2), 1.0;

		return R_ext;
	}

	Eigen::MatrixXd TransformPointsToLocalSystem(
		const Eigen::MatrixXd& projectedPts,
		const Eigen::Vector3d& pointP,
		const Eigen::Vector3d& AxisVector) {

		// Forming the global coordinates matrix
		Eigen::MatrixXd globalCordinates(4, projectedPts.rows());
		for (size_t i = 0; i < projectedPts.rows(); ++i) {
			globalCordinates.col(i).head<3>() = projectedPts.row(i); // Set X, Y, Z coordinates
			globalCordinates(3, i) = 1.0;                        // Set the homogeneous coordinate
		}

		// Construct local coordinate system
		Eigen::Vector3d planeNormalV = pointP.cross(pointP + AxisVector).normalized();
		Eigen::Vector3d localY = AxisVector;
		Eigen::Vector3d localX = localY.cross(planeNormalV).normalized();
		Eigen::Vector3d localOrigin = pointP;

		// Build transformation matrix
		Eigen::Matrix4d T = buildTransformMatrix(localX, localY, planeNormalV, localOrigin);

		// Transform coordinates
		Eigen::MatrixXd localCordinates = T.colPivHouseholderQr().solve(globalCordinates);

		Eigen::MatrixXd pointsOnXOY = localCordinates.topRows(3).transpose();
		return pointsOnXOY;
	}


	Eigen::MatrixXd TransformPointsToGlobalSystem(
		const Eigen::MatrixXd& projectedPts,
		const Eigen::Vector3d& pointP,
		const Eigen::Vector3d& AxisVector) {

		// Forming the global coordinates matrix
		Eigen::MatrixXd localCordinates(4, projectedPts.rows());
		for (size_t i = 0; i < projectedPts.rows(); ++i) {
			localCordinates.col(i).head<3>() = projectedPts.row(i); // Set X, Y, Z coordinates
			localCordinates(3, i) = 1.0;                        // Set the homogeneous coordinate
		}

		// Construct local coordinate system
		Eigen::Vector3d planeNormalV = pointP.cross(pointP + AxisVector).normalized();
		Eigen::Vector3d localY = AxisVector;
		Eigen::Vector3d localX = localY.cross(planeNormalV).normalized();
		Eigen::Vector3d localOrigin = pointP;

		// Build transformation matrix
		Eigen::Matrix4d T = buildTransformMatrix(localX, localY, planeNormalV, localOrigin);

		// Transform coordinates
		Eigen::MatrixXd globalCordinates = T * localCordinates;

		Eigen::MatrixXd pointsOnSpatialPlane = globalCordinates.topRows(3).transpose();
		return pointsOnSpatialPlane;
	}


	Eigen::Vector3d FindClosestPointOnLine(
		const Eigen::Vector3d& testPt,
		const Eigen::Vector3d& linePt1,
		const Eigen::Vector3d& linePt2) {

		Eigen::Vector3d pt1ToTestV = testPt - linePt1; // Vector from the first line point to the test point
		Eigen::Vector3d lineV = linePt2 - linePt1;     // Direction vector of the line
		lineV.normalize();

		double t = pt1ToTestV.dot(lineV);
		Eigen::Vector3d closestPt = linePt1 + t * lineV;

		return closestPt;
	}


	Eigen::MatrixXd CalculateProjectedPoints(
		const Eigen::MatrixXd& V,
		const Eigen::MatrixXi& F,
		const Eigen::Vector3d& pointP,
		const Eigen::Vector3d& AxisVector) {

		std::vector<Eigen::Vector3d> tobeProjectedPts;
		/*
		// Calculate face centers
		for (int i = 0; i < F.rows(); ++i) {
			Eigen::Vector3d faceCenter = Eigen::Vector3d::Zero();
			for (int j = 0; j < F.cols(); ++j) {
				faceCenter += V.row(F(i, j));
			}
			faceCenter /= F.cols();
			tobeProjectedPts.push_back(faceCenter);
		}
		*/

		for (int i = 0; i < V.rows(); ++i) {
			tobeProjectedPts.push_back(V.row(i));
		}

		// Project points onto a plane (including (0,0,0), pointP, pointP+AxisVector)  
		std::vector<Eigen::Vector3d> projectedPts;
		Eigen::Vector3d planeNormalV = (Eigen::Vector3d(pointP).cross(Eigen::Vector3d(pointP + AxisVector))).normalized();

		for (const auto& thisPt : tobeProjectedPts) {
			Eigen::Vector3d closestPt = FindClosestPointOnLine(thisPt, pointP, pointP + AxisVector);
			double radius = (thisPt - closestPt).norm();

			Eigen::Vector3d v1 = planeNormalV.cross(AxisVector).normalized();
			Eigen::Vector3d v2 = planeNormalV.cross(-AxisVector).normalized();

			Eigen::Vector3d p1 = closestPt + v1 * radius;
			Eigen::Vector3d p2 = closestPt + v2 * radius;

			Eigen::Vector3d finalPt = (p1.norm() < p2.norm()) ? p1 : p2;

			projectedPts.push_back(finalPt);
		}

		// Convert std::vector<Eigen::Vector3d> to Eigen::MatrixXd
		Eigen::MatrixXd V_projectedPts(projectedPts.size(), 3);
		for (int i = 0; i < projectedPts.size(); ++i) {
			V_projectedPts.row(i) = projectedPts[i];
		}

		return V_projectedPts;
	}


	void unitizeMeshBoundingBox(
		Eigen::MatrixXd& V,
		Eigen::MatrixXi& F,
		double& scaleFactor) {
		Eigen::Vector3d minCorner = V.colwise().minCoeff();
		Eigen::Vector3d maxCorner = V.colwise().maxCoeff();
		Eigen::Vector3d diagonal = maxCorner - minCorner; // find the bounding box
		double maxEdgeLength = diagonal.maxCoeff(); // Determine the maximum edge length
		scaleFactor = 1.0 / maxEdgeLength;
		V *= scaleFactor;
	}

	void reverse_normals(
		Eigen::MatrixXd& V,
		Eigen::MatrixXi& F,
		Eigen::MatrixXd& N) {
		for (int i = 0; i < F.rows(); ++i) {
			// Swap the first and second vertices of each face
			std::swap(F(i, 0), F(i, 1));
		}

		// Recalculate normals
		igl::per_face_normals(V, F, N);
	}


	// Function to find the minimum generalized eigenvalue and its corresponding eigenvector
	void findMinGeneralizedEigenvalue(
		const Eigen::MatrixXd& N,
		const Eigen::MatrixXd& D,
		double& minEigenvalue,
		Eigen::VectorXd& eigenvector,
		Eigen::Vector3d& maxminEigenValues // the max, min, and max/min eigenvalues
	) {
		Eigen::GeneralizedEigenSolver<Eigen::MatrixXd> solver(N, D);

		/*
		if (solver.info() != Eigen::Success) {
			throw std::runtime_error("Eigenvalue decomposition failed");
		}
		*/

		auto eigenvalues = solver.eigenvalues();
		auto eigenvectors = solver.eigenvectors();

		double minRealEigenvalue = std::numeric_limits<double>::max();
		int minIndex = -1;

		double maxRealEigenvalue = std::numeric_limits<double>::min();
		int maxIndex = -1;

		// Find the minimum and maximum real part of the eigenvalues
		for (int i = 0; i < eigenvalues.size(); ++i) {
			double realValue = abs(eigenvalues[i].real());
			if (realValue > 0 && realValue < minRealEigenvalue) {
				minRealEigenvalue = realValue;
				minIndex = i;
			}

			if (realValue > 0 && realValue < 99999 && realValue > maxRealEigenvalue) {
				maxRealEigenvalue = realValue;
				maxIndex = i;
			}
		}

		/*
		 if (minIndex == -1 || maxIndex == -1) {
			throw std::runtime_error("No positive real eigenvalue found");
		}
		*/


		// Gete the vectors
		minEigenvalue = minRealEigenvalue; // min Eigen value
		eigenvector = eigenvectors.col(minIndex).real(); // min eigen vector
		Eigen::VectorXd maxEigenvector = eigenvectors.col(maxIndex).real();

		double EigenValueMaxOverMin = maxRealEigenvalue / minRealEigenvalue;
		// std::cout << "min eigen value = " << minRealEigenvalue << std::endl;
		// std::cout << "max eigen value = " << maxRealEigenvalue << std::endl;
		// std::cout << "max eigen value / min eigen value = " << EigenValueMaxOverMin << std::endl;
		// std::cout << "eigen values = " << eigenvalues << std::endl;

		maxminEigenValues[0] = maxRealEigenvalue;
		maxminEigenValues[1] = minRealEigenvalue;
		maxminEigenValues[2] = EigenValueMaxOverMin;
	}

	Eigen::Vector3d FindPointOnLine(
		const Eigen::Vector3d& d,   // d - direction vector
		const Eigen::Vector3d& m) { // m - moment vector 

		Eigen::Vector3d pointP;

		if (d.z() != 0) {
			pointP.x() = -m.y() / d.z();
			pointP.y() = m.x() / d.z();
			pointP.z() = 0;
		}
		else if (d.y() != 0) {
			pointP.x() = m.z() / d.y();
			pointP.y() = 0;
			pointP.z() = -m.x() / d.y();
		}
		else if (d.x() != 0) {
			pointP.x() = 0;
			pointP.y() = -m.z() / d.x();
			pointP.z() = m.y() / d.x();
		}

		return pointP;
	}

	double getMinAxis(
		const Eigen::MatrixXd& V,
		const Eigen::MatrixXi& F,
		const Eigen::MatrixXd N,
		Eigen::Vector3d& pointP,
		Eigen::Vector3d& AxisVector,
		Eigen::Vector3d& maxminEigenValues)
	{
		// This function check how close a patch is from being a rotational patch
		// based on paper "Rotational and helical surface approximation for reverse engineering" (H. Pottmann and T. Randrup, 1997)

		// Input: 
		// an arbitrary triangle mesh (doesn't have to be a quad patch for this function)

		// Output:
		// an error, reflect how close it is from a rotational patch
		// a line, the best-fit rotation axis (defined by pointP and the axis vector)

		// build Matrix F
		int faceCount = F.rows();
		Eigen::MatrixXd matrixF(faceCount, 6);
		std::vector<Eigen::VectorXd> vectorsV(6, Eigen::VectorXd(faceCount));

		for (int i = 0; i < faceCount; ++i) {
			Eigen::Vector3d faceCenter = (V.row(F(i, 0)) + V.row(F(i, 1)) + V.row(F(i, 2))) / 3.0; // face center
			Eigen::Vector3d faceNormal = N.row(i); // face normal
			Eigen::Vector3d faceNormal_bar = faceCenter.cross(faceNormal);
			matrixF.row(i) << faceNormal.transpose(), faceNormal_bar.transpose();

			for (int j = 0; j < 6; ++j) {
				vectorsV[j](i) = matrixF(i, j);
			}
		}

		// build Matrix N -- from face normal vectors alone
		//                -- or from normal vectors and the cross field directions? (explore here later)
		Eigen::MatrixXd N_matrix = Eigen::MatrixXd::Zero(6, 6);
		for (int i = 0; i < 6; ++i) {
			for (int j = 0; j < 6; ++j) {
				N_matrix(i, j) = vectorsV[i].dot(vectorsV[j]);
			}
		}

		// build Matrix D
		Eigen::MatrixXd D_matrix = Eigen::MatrixXd::Identity(6, 6);
		for (int i = 0; i < 3; ++i) {
			D_matrix(i, i) = 0;
		}

		// solve generalized eigenvalue problem: N - (lamda * D) X = 0
		double minEigenvalue;
		Eigen::VectorXd eigenvector;
		findMinGeneralizedEigenvalue(N_matrix, D_matrix, minEigenvalue, eigenvector, maxminEigenValues);
		// std::cout << "Minimum Eigenvalue: " << minEigenvalue << std::endl;
		// std::cout << "Corresponding Eigenvector: \n" << eigenvector << std::endl;

		// std::cout << "Matrix D:" << std::endl;
		// printMatrix(matrixF);

		// obtain the objective function 
		double minRoot = minEigenvalue;
		Eigen::MatrixXd matrix = N_matrix - minRoot * D_matrix;
		Eigen::VectorXd result = matrix * eigenvector;
		// std::cout << "matrix * eigenvector: \n" << result << std::endl;

		Eigen::Vector3d c_bar(eigenvector[0], eigenvector[1], eigenvector[2]);
		Eigen::Vector3d c(eigenvector[3], eigenvector[4], eigenvector[5]);
		// std::cout << " Error 2 : " << c_bar.transpose().dot(c) << std::endl;

		// derive the axis
		Eigen::VectorXd FinalAxis(6);
		FinalAxis << c_bar(0), c_bar(1), c_bar(2), c(0), c(1), c(2);

		// obj Function (i.e., residual error), which is normalized w.r.t. the face number
		double objFunc = (FinalAxis.transpose() * N_matrix * FinalAxis)(0, 0) / static_cast<double>(faceCount);

		AxisVector = c.normalized();
		double p = (c.dot(c_bar)) / (c.squaredNorm());
		Eigen::Vector3d momentVector = (c_bar - p * c) / c.norm();

		// the correct objective function
		Eigen::VectorXd FinalAxis2(6);
		for (int i = 0; i < 3; ++i) { FinalAxis2[i] = momentVector[i]; }
		for (int i = 3; i < 6; ++i) { FinalAxis2[i] = AxisVector[i - 3]; }
		double objFunc2 = (FinalAxis2.transpose() * N_matrix * FinalAxis2)(0, 0) / static_cast<double>(faceCount);

		// std::cout << "Value of objective function (i.e., error) : " << objFunc2 << std::endl;

		// retrieve one point on the line
		pointP = FindPointOnLine(AxisVector, momentVector);

		// move to the center
		Eigen::Vector3d meanPosition (0,0,0);
		for (int i = 0; i < V.rows(); i++){
			meanPosition += V.row(i);
		}
		meanPosition /= (double) V.rows();

		Eigen::Vector3d vv1 = meanPosition - pointP;
		Eigen::Vector3d vv2 = vv1.dot(AxisVector) * (AxisVector);
		Eigen::Vector3d closestPoint = pointP + vv2;

		Eigen::Vector3d linePoint1 = closestPoint + 1 * AxisVector;
		Eigen::Vector3d linePoint2 = closestPoint - 1 * AxisVector;

		// At the end of your computation:
		pointP = closestPoint;
		AxisVector = AxisVector;

		return objFunc2; // Return the computed objective function value
	}


	void getAllAxis(
		const Eigen::MatrixXd& V,
		const Eigen::MatrixXi& F,
		const Eigen::MatrixXd N,
		Eigen::MatrixXd& axisPoints,
		Eigen::MatrixXd& AxisVectors,
		Eigen::Vector3d& allEigenValues)
	{
		// build Matrix F
		int faceCount = F.rows();
		Eigen::MatrixXd matrixF(faceCount, 6);
		std::vector<Eigen::VectorXd> vectorsV(6, Eigen::VectorXd(faceCount));

		for (int i = 0; i < faceCount; ++i) {
			Eigen::Vector3d faceCenter = (V.row(F(i, 0)) + V.row(F(i, 1)) + V.row(F(i, 2))) / 3.0; // face center
			Eigen::Vector3d faceNormal = N.row(i); // face normal
			Eigen::Vector3d faceNormal_bar = faceCenter.cross(faceNormal);
			matrixF.row(i) << faceNormal.transpose(), faceNormal_bar.transpose();
			for (int j = 0; j < 6; ++j) {vectorsV[j](i) = matrixF(i, j);}
		}

		// build Matrix N -- from face normal vectors alone
		//                -- or from normal vectors and the cross field directions? (explore here later)
		Eigen::MatrixXd N_matrix = Eigen::MatrixXd::Zero(6, 6);
		for (int i = 0; i < 6; ++i) {
			for (int j = 0; j < 6; ++j) {
				N_matrix(i, j) = vectorsV[i].dot(vectorsV[j]);
			}
		}

		// build Matrix D
		Eigen::MatrixXd D_matrix = Eigen::MatrixXd::Identity(6, 6);
		for (int i = 0; i < 3; ++i) {
			D_matrix(i, i) = 0;
		}

		// solve generalized eigenvalue problem: N - (lamda * D) X = 0
		Eigen::GeneralizedEigenSolver<Eigen::MatrixXd> solver(N_matrix, D_matrix);
		auto eigenvalues = solver.eigenvalues();
		auto eigenvectors = solver.eigenvectors();

		AxisVectors.resize(3, 3);
		axisPoints.resize(3, 3);
		Eigen::Vector3d validEigenValues; // get the valid, real part
		Eigen::Matrix3d validEigenVectors; // get the valid, real part
		int iter = 0;
		for (int i = 0; i < 6; i++) {
			double real = eigenvalues[i].real();
			double image = eigenvalues[i].imag();
			if (image == 0 && real > 0 && real < 999999) {
				validEigenValues[iter] = eigenvalues[i].real();
				auto eigenvector = eigenvectors.col(i).real();
				Eigen::Vector3d c_bar(eigenvector[0], eigenvector[1], eigenvector[2]);
				Eigen::Vector3d c(eigenvector[3], eigenvector[4], eigenvector[5]);

				Eigen::VectorXd FinalAxis(6);
				FinalAxis << c_bar(0), c_bar(1), c_bar(2), c(0), c(1), c(2);

				// axis direction
				auto AxisVector = c.normalized();
				double p = (c.dot(c_bar)) / (c.squaredNorm());
				Eigen::Vector3d momentVector = (c_bar - p * c) / c.norm();
				AxisVectors.row(iter) = AxisVector;

				// get anchor point
				auto pointP = FindPointOnLine(AxisVector, momentVector);
				Eigen::Vector3d vv1 = V.row(0).transpose() - pointP;
				Eigen::Vector3d vv2 = vv1.dot(AxisVector) * (AxisVector);
				Eigen::Vector3d closestPoint = pointP + vv2;
				pointP = closestPoint;
				axisPoints.row(iter) = pointP;

				iter++;
			}
		}

		allEigenValues = validEigenValues;
	}


	void ExtractArcRangle(
		const Eigen::MatrixXd& V,
		double& minAngle,
		double& maxAngle,
		const Eigen::Vector3d& AxisAnchorPt,
		const Eigen::Vector3d& AxisVector)
	{
		// extract the range of the arc
		Eigen::Vector3d unitAxisVector = AxisVector / AxisVector.norm();

		Eigen::Vector3d basePt(0, 0, 0);
		Eigen::Vector3d closestBasePt = ((basePt - AxisAnchorPt).dot(unitAxisVector)) * unitAxisVector + AxisAnchorPt;
		Eigen::Vector3d baseV = basePt - closestBasePt;
		Eigen::Vector3d basePlaneNromal = unitAxisVector;

		maxAngle = -9999;
		minAngle = 9999;
		double minPositiveAngle(9999);
		double maxNegativeAngle(-9999);
		for (int i = 0; i < V.rows(); i++)
		{
			Eigen::Vector3d thisPt(V.row(i).transpose());
			Eigen::Vector3d closestPt = ((thisPt - AxisAnchorPt).dot(unitAxisVector)) * unitAxisVector + AxisAnchorPt;
			Eigen::Vector3d thisV = thisPt - closestPt;

			double angle = acos((baseV / baseV.norm()).dot(thisV / thisV.norm())); //in radian
			if ((baseV.cross(thisV)).dot(basePlaneNromal) < 0) { angle *= -1; }

			if (angle > 0 && angle < minPositiveAngle) { minPositiveAngle = angle; }
			if (angle < 0 && angle > maxNegativeAngle) { maxNegativeAngle = angle; }
			if (angle > maxAngle) { maxAngle = angle; }
			if (angle < minAngle) { minAngle = angle; }
		}

		if (maxAngle > TEMP_PI - 0.01 && minAngle < -(TEMP_PI - 0.01))
		{
			maxAngle = 2 * TEMP_PI + maxNegativeAngle;
			minAngle = minPositiveAngle;
		}
	}

	// Function to rotate a point around an axis by a given angle
	Eigen::Vector3d rotatePointAroundAxis(
		const Eigen::Vector3d& point,
		const Eigen::Vector3d& axis,
		double angle,
		const Eigen::Vector3d& anchor) {
		Eigen::Vector3d pointTranslated = point - anchor;
		Eigen::Matrix3d rotationMatrix;
		rotationMatrix = Eigen::AngleAxisd(angle, axis.normalized());
		return rotationMatrix * pointTranslated + anchor;
	}

	// Function to create the rotational patch
	void createRotationalPatch(
		Eigen::MatrixXd& profileCurveMatrix,
		const Eigen::Vector3d& axisAnchor,
		const Eigen::Vector3d& axisVector,
		double minAngle,
		double maxAngle,
		Eigen::MatrixXd& V,
		Eigen::MatrixXi& F,
		double res1 = 100, // resolution for the profile curve
		double res2 = 100  // resolution for the rotation angle
	){
		std::vector<Eigen::Vector3d> profileCurve;
		profileCurve.reserve(profileCurveMatrix.rows());

		int rowNum = profileCurveMatrix.rows();
		for (int i = 0; i < res1; ++i) {
			Eigen::Vector3d vec = profileCurveMatrix.row((int)(rowNum/ res1 * i));
			profileCurve.push_back(vec);
		}
		profileCurve.push_back(profileCurveMatrix.row(profileCurveMatrix.rows() - 1));

		std::vector<Eigen::Vector3d> vertices;
		double angleStep = (maxAngle - minAngle) / res2;  // Adjust step size as needed

		for (double angle = minAngle; angle <= maxAngle; angle += angleStep) {
			for (const auto& point : profileCurve) {
				vertices.push_back(rotatePointAroundAxis(point, axisVector, angle, axisAnchor));
			}
		}
		for (const auto& point : profileCurve) {
			vertices.push_back(rotatePointAroundAxis(point, axisVector, maxAngle, axisAnchor));
		}

		// Create faces
		std::vector<Eigen::Vector3i> faces;
		int numProfilePoints = profileCurve.size();
		for (int i = 0; i < vertices.size() - numProfilePoints; i++) {
			if ((i + 1) % numProfilePoints == 0) continue;
			faces.push_back(Eigen::Vector3i(i, i + 1, i + numProfilePoints));
			faces.push_back(Eigen::Vector3i(i + 1, i + numProfilePoints + 1, i + numProfilePoints));
		}

		// Convert to Eigen matrices
		V.resize(vertices.size(), 3);
		F.resize(faces.size(), 3);
		for (size_t i = 0; i < vertices.size(); ++i) {
			V.row(i) = vertices[i];
		}
		for (size_t i = 0; i < faces.size(); ++i) {
			F.row(i) = faces[i];
		}
	}


	//******************************************************
	//      functions for fitting a b-spline curve
	//******************************************************

	bool circleFromPoints(const Vector2d& p1, const Vector2d& p2, const Vector2d& p3, Vector2d& center, double& radius) {
		double dA = p1.squaredNorm();
		double dB = p2.squaredNorm();
		double dC = p3.squaredNorm();

		double aux1 = (dA * (p3[1] - p2[1]) + dB * (p1[1] - p3[1]) + dC * (p2[1] - p1[1]));
		double aux2 = -(dA * (p3[0] - p2[0]) + dB * (p1[0] - p3[0]) + dC * (p2[0] - p1[0]));
		double div = (2 * (p1[0] * (p3[1] - p2[1]) + p2[0] * (p1[1] - p3[1]) + p3[0] * (p2[1] - p1[1])));

		if (div == 0) {
			cout << "this is a very flat region" << endl;
			return false;
		}

		center[0] = aux1 / div;
		center[1] = aux2 / div;
		radius = (center - p1).norm(); // Use the distance between the center and any of the points as the radius

		return true;
	}

	std::vector<Eigen::Vector2d> initCtrlPtsFrom3Pts_openCurve(
		const vector<Vector2d>& points,
		int controlNum) {
		// Function to find segmentation points on the arc
		Eigen::Vector2d startPt = points[0];
		Eigen::Vector2d midPt = points[2];
		Eigen::Vector2d endPt = points[1];
		Eigen::Vector2d center;
		double radius;
		circleFromPoints(startPt, midPt, endPt, center, radius);

		std::vector<Eigen::Vector2d> internalPts;
		auto angle = [&](const Eigen::Vector2d& p) {
			Eigen::Vector2d d = p - center;
			return std::atan2(d.y(), d.x());
		};

		double startAngle = angle(startPt);
		double endAngle = angle(endPt);
		if (startAngle > endAngle) endAngle += 2 * TEMP_PI; // Correct direction

		double angleIncrement = (endAngle - startAngle) / (controlNum - 3);
		for (int i = 0; i < controlNum - 2; ++i) {
			double currentAngle = startAngle + angleIncrement * i;
			Eigen::Vector2d pt = center + Eigen::Vector2d(radius * cos(currentAngle), radius * sin(currentAngle));
			internalPts.push_back(pt);
			// cout << "minAngle :" << startAngle << "maxAngle :" << endAngle << "; currentAngle :" << currentAngle << endl;
		}

		// make this curve pass through the end points
		vector<Vector2d> controlPs;
		for (size_t i = 0; i < controlNum; ++i)
		{
			Vector2d pt;
			if (i == 0) { pt = 2 * internalPts[0] - internalPts[1]; }
			else if (i == controlNum - 1) { pt = 2 * internalPts[controlNum - 3] - internalPts[controlNum - 4]; }
			else { pt = internalPts[i - 1]; }
			controlPs.push_back(pt);
		}

		return controlPs;
	}

	void initControlPoint_openCurve(
		const vector<Vector2d>& points,
		vector<Vector2d>& controlPs,
		int controlNum,
		EInitType initType)
	{
		// compute the initial control points from an arc
		controlPs.clear();

		// find the best-fit arc
		// (xc, yc) - circle center; R - circle radius; [minAngle, maxAngle] arc range
		double xc, yc, R, minAngle, maxAngle;
		FindBestFitCircle(points, xc, yc, R, minAngle, maxAngle);

		// get the initial control points by equally subdividing the arc
		vector<Vector2d> internalPts;
		for (size_t i = 0; i < controlNum - 2; ++i)
		{
			double thetaArc = (maxAngle - minAngle) / (double)(controlNum - 3) * i + minAngle;
			Vector2d pos = Vector2d(xc, yc) + R * Vector2d(cos(thetaArc), sin(thetaArc));
			internalPts.push_back(pos);
			// cout << "minAngle :" << minAngle << "maxAngle :" << maxAngle << "; theta :" << thetaArc << endl;
			// cout << "pos : " << pos.x() << ", " << pos.y() << endl;
		}

		// make this curve pass through the end points
		for (size_t i = 0; i < controlNum; ++i)
		{
			Vector2d pt;
			if (i == 0) { pt = 2 * internalPts[0] - internalPts[1]; }
			else if (i == controlNum - 1) { pt = 2 * internalPts[controlNum - 3] - internalPts[controlNum - 4]; }
			else { pt = internalPts[i - 1]; }
			controlPs.push_back(pt);
		}

	}

	void FindBestFitCircle(
		const std::vector<Eigen::Vector2d>& points,
		double& xc,
		double& yc,
		double& R,
		double& minAngle,
		double& maxAngle) {
		// Find the best-fit circle and extract the arc [minAngle, maxAngle];
		// An implementation based on paper "A simple approach for the estimation of circular arc center and its radius"
		// based on a matlab implementation: https://au.mathworks.com/matlabcentral/fileexchange/44219-fast-circle-fitting-using-landau-method
		// (xc, yc) - circle center; R - circle radius; [minAngle, maxAngle] arc range

		int N = points.size();
		double p1 = 0.0, p2 = 0.0, p3 = 0.0, p4 = 0.0, p5 = 0.0;
		double p6 = 0.0, p7 = 0.0, p8 = 0.0, p9 = 0.0;

		for (int i = 0; i < N; ++i) {
			double xi = points[i][0];
			double yi = points[i][1];
			p1 += xi;
			p2 += xi * xi;
			p3 += xi * yi;
			p4 += yi;
			p5 += yi * yi;
			p6 += xi * xi * xi;
			p7 += xi * yi * yi;
			p8 += yi * yi * yi;
			p9 += xi * xi * yi;
		}

		double a1 = 2 * (p1 * p1 - N * p2);
		double b1 = 2 * (p1 * p4 - N * p3);
		double a2 = b1;
		double b2 = 2 * (p4 * p4 - N * p5);
		double c1 = p2 * p1 - N * p6 + p1 * p5 - N * p7;
		double c2 = p2 * p4 - N * p8 + p4 * p5 - N * p9;

		xc = (c1 * b2 - c2 * b1) / (a1 * b2 - a2 * b1);
		yc = (a1 * c2 - a2 * c1) / (a1 * b2 - a2 * b1);
		R = std::sqrt((p2 - 2 * p1 * xc + N * xc * xc + p5 - 2 * p4 * yc + N * yc * yc) / N);

		// extract the range of the arc
		Eigen::Vector3d baseV(1, 0, 0);
		Eigen::Vector3d baseV2(1, 1, 0);
		Eigen::Vector3d basePlaneNromal = baseV.cross(baseV2); // counterclockwise

		maxAngle = -9999;
		minAngle = 9999;
		double minPositiveAngle(9999);
		double maxNegativeAngle(-9999);
		for (int i = 0; i < points.size(); i++)
		{
			Eigen::Vector3d thisV(points[i][0] - xc, points[i][1] - yc, 0);
			double angle = acos((baseV / baseV.norm()).dot(thisV / thisV.norm())); //in radian
			if ((baseV.cross(thisV)).dot(basePlaneNromal) < 0) { angle *= -1; }

			if (angle > 0 && angle < minPositiveAngle) { minPositiveAngle = angle; }
			if (angle < 0 && angle > maxNegativeAngle) { maxNegativeAngle = angle; }
			if (angle > maxAngle) { maxAngle = angle; }
			if (angle < minAngle) { minAngle = angle; }
		}

		if (maxAngle > TEMP_PI - 0.01 && minAngle < -(TEMP_PI - 0.01))
		{
			maxAngle = 2 * TEMP_PI + maxNegativeAngle;
			minAngle = minPositiveAngle;
		}
	}


	double apply(
		const vector<Vector2d>& points,
		CubicBSplineCurve& curve,
		int controlNum /* = 8 */,
		int maxIterNum  /*= 30 */,
		double alpha /* = 0.002 */,
		double gama /* = 0.002 */,
		double eplison /* = 0.0001 */,
		EInitType initType /* =SPHERE_INIT */)
	{
		// controlNum = controlNum/4*4; 

		// initialize the cube B-spline control points based on the best-fit arc
		CubicBSplineCurve* spline = &curve;
		vector<Vector2d> controlPs;
		initControlPoint_openCurve(points, controlPs, controlNum, initType);
		spline->setNewControl_openCurve(controlPs);

		// update the control point
		// compute the terms for F1 and F2 in Eq. (11) of the original paper
		MatrixXd pm = spline->getSIntegralSq_openCurve(); // second order derivative
		MatrixXd sm = spline->getFIntegralSq_openCurve(); // first order derivative

		// std::cout << "Matrix:\n" << pm << std::endl;
		// std::cout << "Matrix:\n" << sm << std::endl;

		// find the foot print, return the parameter values of corresponding test points
		std::vector< std::pair<int, double> > parameters;
		double fsd = spline->findFootPrint_openCurve(points, parameters);

		int iterNum = 0;
		int repeatTimes = 0;
		while (fsd > eplison && iterNum < maxIterNum)
		{
			MatrixXd ehm(2 * controlNum, 2 * controlNum);
			VectorXd ehv(2 * controlNum);

			// (A+C+D)X = B
			ehm.setZero(); // matrix A 
			ehv.setZero(); // matrix B

			// compute h(D)
			for (int i = 0; i < (int)parameters.size(); i++)
			{
				// for the t of each test point, calculate its part of the objective function
				Vector2d neip = spline->getPos(parameters[i]); // the corresponding point with the t
				Vector2d Tkv = spline->getTangent(parameters[i]);
				Vector2d Nkv = spline->getNormal(parameters[i]);

				VectorXd coffv = spline->getCoffe_openCurve(parameters[i]);

				MatrixXd tempcoffm1(controlNum, 1);
				for (int ij = 0; ij < controlNum; ij++)
					tempcoffm1(ij, 0) = coffv[ij];

				MatrixXd tempcoffm = tempcoffm1 * (tempcoffm1.transpose());

				// ===================== SD error function ===================================
				// compute d, rho, Tkv, Nkv
				double kappa = spline->getCurvature(parameters[i]);
				double rho = 10e+6;
				double d = (points[i] - neip).norm();
				Vector2d Kv(0.0, 0.0);
				bool sign = true;
				if (kappa != 0.0f)
				{
					rho = 1 / kappa;
					Kv = spline->getCurvCenter(parameters[i]); // curvature circle center
					double ddd = (Kv - neip).norm();
					sign = spline->checkSameSide(Kv, points[i], neip);
				}

				// check if outer data point, use the PD error term here
				double weight = 100; // weight to favour end points
				double theta = TEMP_PI / 2.0;
				int segmentIndex = parameters[i].first;
				double local_t = parameters[i].second;
				if ((segmentIndex == 0 && local_t < 0.01) || (segmentIndex == controlNum - 4 && local_t > 0.99))
				{
					Vector2d PtoXpV(points[i].x() - neip.x(), points[i].y() - neip.y());
					PtoXpV /= PtoXpV.norm();
					theta = acos(Tkv.dot(PtoXpV));
					if (theta > TEMP_PI / 2) theta = TEMP_PI - theta;

					for (int i2 = 0; i2 < controlNum; i2++)
					{
						for (int j = 0; j < controlNum; j++)
						{
							double fp = tempcoffm(i2, j) * cos(theta) * weight;
							ehm(i2, j) += fp;
							ehm(i2 + controlNum, j + controlNum) += fp;
						}
						ehv[i2] += coffv[i2] * points[i].x() * cos(theta) * weight;
						ehv[i2 + controlNum] += coffv[i2] * points[i].y() * cos(theta) * weight;
					}
				}
				// ==========================

				// the Tk part of equation (10) in the paper
				double fxx = Tkv.x() * Tkv.x();
				double fyy = Tkv.y() * Tkv.y();
				double fxy = Tkv.x() * Tkv.y();
				if (!sign)
				{
					d = -d;
					VectorXd tempv1 = (coffv) * (d / (d - rho)) * (fxx * points[i].x() + fxy * points[i].y());
					VectorXd tempv2 = (coffv) * (d / (d - rho)) * (fyy * points[i].y() + fxy * points[i].x());
					for (int i2 = 0; i2 < controlNum; i2++)
					{
						for (int j = 0; j < controlNum; j++)
						{
							double fp = (d / (d - rho)) * tempcoffm(i2, j) * (1 - cos(theta));
							ehm(i2, j) += fxx * fp;
							ehm(i2, j + controlNum) += fxy * fp;
							ehm(i2 + controlNum, j) += fxy * fp;
							ehm(i2 + controlNum, j + controlNum) += fyy * fp;
						}
						ehv[i2] += tempv1[i2] * (1 - cos(theta));
						ehv[i2 + controlNum] += tempv2[i2] * (1 - cos(theta));
					}
				}
				// ==========================

				// the Nk part of equation (10) in the paper
				fxx = Nkv.x() * Nkv.x();
				fyy = Nkv.y() * Nkv.y();
				fxy = Nkv.x() * Nkv.y();
				VectorXd tempv1 = (coffv) * (fxx * points[i].x() + fxy * points[i].y());
				VectorXd tempv2 = (coffv) * (fyy * points[i].y() + fxy * points[i].x());

				for (int i2 = 0; i2 < controlNum; i2++)
				{
					for (int j = 0; j < controlNum; j++)
					{
						double fp = tempcoffm(i2, j) * (1 - cos(theta));
						ehm(i2, j) += fxx * fp;
						ehm(i2, j + controlNum) += fxy * fp;
						ehm(i2 + controlNum, j) += fxy * fp;
						ehm(i2 + controlNum, j + controlNum) += fyy * fp;
					}
					ehv[i2] += tempv1[i2] * (1 - cos(theta));
					ehv[i2 + controlNum] += tempv2[i2] * (1 - cos(theta));
				}
				// ==========================
				// ===================== SD error function ===================================
			}

			//solve the function fm * X = ehv2
			MatrixXd fm = ehm * 0.5 + pm * alpha + sm * gama;
			VectorXd ehv2 = ehv * 0.5;
			VectorXd resultxy = fm.jacobiSvd(Eigen::ComputeThinU | ComputeThinV).solve(ehv2);

			// update the curve from the derived control points
			for (int i = 0; i < controlNum; i++)
				controlPs[i] = Vector2d(resultxy[i], resultxy[i + controlNum]);
			spline->setNewControl_openCurve(controlPs);

			double fsd_next = spline->findFootPrint_openCurve(points, parameters);
			// check if converged
			if (abs(fsd_next - fsd) < 1e-5) { repeatTimes++; }
			else { repeatTimes = 0; }

			if (repeatTimes > 5) break;

			// std::cout << "iter Num = " << iterNum << "; Error = " << fsd << "; repeatTimes = " << repeatTimes << std::endl;

			++iterNum;
			fsd = fsd_next;
		}

		return fsd;
	}

	double apply_givenInitialization(
		const vector<Vector2d>& points,
		CubicBSplineCurve& curve,
		int controlNum /* = 8 */,
		int maxIterNum  /*= 30 */,
		double alpha /* = 0.002 */,
		double gama /* = 0.002 */,
		double eplison /* = 0.0001 */,
		vector<Vector2d>& iniControlPs)
	{
		// controlNum = controlNum/4*4; 

		// initialize the cube B-spline control points based on the best-fit arc
		CubicBSplineCurve* spline = &curve;
		vector<Vector2d> controlPs = iniControlPs;
		spline->setNewControl_openCurve(controlPs);

		// update the control point
		// compute the terms for F1 and F2 in Eq. (11) of the original paper
		MatrixXd pm = spline->getSIntegralSq_openCurve(); // second order derivative
		MatrixXd sm = spline->getFIntegralSq_openCurve(); // first order derivative

		// std::cout << "Matrix:\n" << pm << std::endl;
		// std::cout << "Matrix:\n" << sm << std::endl;

		// find the foot print, return the parameter values of corresponding test points
		std::vector< std::pair<int, double> > parameters;
		double fsd = spline->findFootPrint_openCurve(points, parameters);

		int iterNum = 0;
		int repeatTimes = 0;
		while (fsd > eplison && iterNum < maxIterNum)
		{
			MatrixXd ehm(2 * controlNum, 2 * controlNum);
			VectorXd ehv(2 * controlNum);

			// (A+C+D)X = B
			ehm.setZero(); // matrix A 
			ehv.setZero(); // matrix B

			// compute h(D)
			for (int i = 0; i < (int)parameters.size(); i++)
			{
				// for the t of each test point, calculate its part of the objective function
				Vector2d neip = spline->getPos(parameters[i]); // the corresponding point with the t
				Vector2d Tkv = spline->getTangent(parameters[i]);
				Vector2d Nkv = spline->getNormal(parameters[i]);

				VectorXd coffv = spline->getCoffe_openCurve(parameters[i]);

				MatrixXd tempcoffm1(controlNum, 1);
				for (int ij = 0; ij < controlNum; ij++)
					tempcoffm1(ij, 0) = coffv[ij];

				MatrixXd tempcoffm = tempcoffm1 * (tempcoffm1.transpose());

				// ===================== SD error function ===================================
				// compute d, rho, Tkv, Nkv
				double kappa = spline->getCurvature(parameters[i]);
				double rho = 10e+6;
				double d = (points[i] - neip).norm();
				Vector2d Kv(0.0, 0.0);
				bool sign = true;
				if (kappa != 0.0f)
				{
					rho = 1 / kappa;
					Kv = spline->getCurvCenter(parameters[i]); // curvature circle center
					double ddd = (Kv - neip).norm();
					sign = spline->checkSameSide(Kv, points[i], neip);
				}

				// check if outer data point, use the PD error term here
				double weight = 100; // weight to favour end points
				double theta = TEMP_PI / 2.0;
				int segmentIndex = parameters[i].first;
				double local_t = parameters[i].second;
				if ((segmentIndex == 0 && local_t < 0.01) || (segmentIndex == controlNum - 4 && local_t > 0.99))
				{
					Vector2d PtoXpV(points[i].x() - neip.x(), points[i].y() - neip.y());
					PtoXpV /= PtoXpV.norm();
					theta = acos(Tkv.dot(PtoXpV));
					if (theta > TEMP_PI / 2) theta = TEMP_PI - theta;

					for (int i2 = 0; i2 < controlNum; i2++)
					{
						for (int j = 0; j < controlNum; j++)
						{
							double fp = tempcoffm(i2, j) * cos(theta) * weight;
							ehm(i2, j) += fp;
							ehm(i2 + controlNum, j + controlNum) += fp;
						}
						ehv[i2] += coffv[i2] * points[i].x() * cos(theta) * weight;
						ehv[i2 + controlNum] += coffv[i2] * points[i].y() * cos(theta) * weight;
					}
				}
				// ==========================

				// the Tk part of equation (10) in the paper
				double fxx = Tkv.x() * Tkv.x();
				double fyy = Tkv.y() * Tkv.y();
				double fxy = Tkv.x() * Tkv.y();
				if (!sign)
				{
					d = -d;
					VectorXd tempv1 = (coffv) * (d / (d - rho)) * (fxx * points[i].x() + fxy * points[i].y());
					VectorXd tempv2 = (coffv) * (d / (d - rho)) * (fyy * points[i].y() + fxy * points[i].x());
					for (int i2 = 0; i2 < controlNum; i2++)
					{
						for (int j = 0; j < controlNum; j++)
						{
							double fp = (d / (d - rho)) * tempcoffm(i2, j) * (1 - cos(theta));
							ehm(i2, j) += fxx * fp;
							ehm(i2, j + controlNum) += fxy * fp;
							ehm(i2 + controlNum, j) += fxy * fp;
							ehm(i2 + controlNum, j + controlNum) += fyy * fp;
						}
						ehv[i2] += tempv1[i2] * (1 - cos(theta));
						ehv[i2 + controlNum] += tempv2[i2] * (1 - cos(theta));
					}
				}
				// ==========================

				// the Nk part of equation (10) in the paper
				fxx = Nkv.x() * Nkv.x();
				fyy = Nkv.y() * Nkv.y();
				fxy = Nkv.x() * Nkv.y();
				VectorXd tempv1 = (coffv) * (fxx * points[i].x() + fxy * points[i].y());
				VectorXd tempv2 = (coffv) * (fyy * points[i].y() + fxy * points[i].x());

				for (int i2 = 0; i2 < controlNum; i2++)
				{
					for (int j = 0; j < controlNum; j++)
					{
						double fp = tempcoffm(i2, j) * (1 - cos(theta));
						ehm(i2, j) += fxx * fp;
						ehm(i2, j + controlNum) += fxy * fp;
						ehm(i2 + controlNum, j) += fxy * fp;
						ehm(i2 + controlNum, j + controlNum) += fyy * fp;
					}
					ehv[i2] += tempv1[i2] * (1 - cos(theta));
					ehv[i2 + controlNum] += tempv2[i2] * (1 - cos(theta));
				}
				// ==========================
				// ===================== SD error function ===================================
			}

			//solve the function fm * X = ehv2
			MatrixXd fm = ehm * 0.5 + pm * alpha + sm * gama;
			VectorXd ehv2 = ehv * 0.5;
			VectorXd resultxy = fm.jacobiSvd(Eigen::ComputeThinU | ComputeThinV).solve(ehv2);

			// update the curve from the derived control points
			for (int i = 0; i < controlNum; i++)
				controlPs[i] = Vector2d(resultxy[i], resultxy[i + controlNum]);
			spline->setNewControl_openCurve(controlPs);

			double fsd_next = spline->findFootPrint_openCurve(points, parameters);
			// check if converged
			if (abs(fsd_next - fsd) < 1e-5) { repeatTimes++; }
			else { repeatTimes = 0; }

			if (repeatTimes > 5) break;

			// std::cout << "iter Num = " << iterNum << "; Error = " << fsd << "; repeatTimes = " << repeatTimes << std::endl;

			++iterNum;
			fsd = fsd_next;
		}

		return fsd;
	}

	double apply_givenIni_normal(
		const vector<Vector2d>& points,
		const vector<Vector2d>& ptNormals,
		CubicBSplineCurve& curve,
		int controlNum /* = 8 */,
		int maxIterNum  /*= 30 */,
		double alpha /* = 0.002 */,
		double gama /* = 0.002 */,
		double eplison /* = 0.0001 */,
		vector<Vector2d> iniControlPs)
	{
		// the best method for fitting a spline curve
		// this function considers the normal of the test points,
		// requiring the tangent of the closest ponit to be orthogonal to the normal vector

		// initialize with given control points
		CubicBSplineCurve* spline = &curve;
		vector<Vector2d> controlPs = iniControlPs;
		spline->setNewControl_openCurve(iniControlPs);

		// update the control point
		// compute the terms for F1 and F2 in Eq. (11) of the original paper
		MatrixXd pm = spline->getSIntegralSq_openCurve(); // second order derivative
		MatrixXd sm = spline->getFIntegralSq_openCurve(); // first order derivative

		// find the foot print, return the parameter values of corresponding test points
		std::vector< std::pair<int, double> > parameters;
		double fsd = spline->findFootPrint_openCurve(points, parameters);

		int iterNum = 0;
		int repeatTimes = 0;
		while (fsd > eplison && iterNum < maxIterNum)
		{
			MatrixXd ehm(2 * controlNum, 2 * controlNum);
			VectorXd ehv(2 * controlNum);

			// (A+C+D)X = B
			ehm.setZero(); // matrix A 
			ehv.setZero(); // matrix B

			// compute h(D)
			for (int i = 0; i < (int)parameters.size(); i++)
			{
				// for the t of each test point, calculate its part of the objective function
				Vector2d neip = spline->getPos(parameters[i]); // the corresponding point with the t
				Vector2d Tkv = spline->getTangent(parameters[i]);
				Vector2d Nkv = spline->getNormal(parameters[i]);

				VectorXd coffv = spline->getCoffe_openCurve(parameters[i]);

				MatrixXd tempcoffm1(controlNum, 1);
				for (int ij = 0; ij < controlNum; ij++) { tempcoffm1(ij, 0) = coffv[ij]; }
				MatrixXd tempcoffm = tempcoffm1 * (tempcoffm1.transpose());

				// ===================== SD error function ===================================
				// compute d, rho, Tkv, Nkv
				double kappa = spline->getCurvature(parameters[i]);
				double rho = 10e+6;
				double d = (points[i] - neip).norm();
				Vector2d Kv(0.0, 0.0);
				bool sign = true;
				if (kappa != 0.0f)
				{
					rho = 1 / kappa;
					Kv = spline->getCurvCenter(parameters[i]); // curvature circle center
					double ddd = (Kv - neip).norm();
					sign = spline->checkSameSide(Kv, points[i], neip);
				}

				// check if outer data point, use the PD error term here
				double weight = 100; // weight to favour end points
				double theta = TEMP_PI / 2.0;
				int segmentIndex = parameters[i].first;
				double local_t = parameters[i].second;
				Vector2d PtoXpV(points[i].x() - neip.x(), points[i].y() - neip.y());
				if (((segmentIndex == 0 && local_t < 0.01) || (segmentIndex == controlNum - 4 && local_t > 0.99)) && PtoXpV.norm() != 0.0)
				{
					PtoXpV /= PtoXpV.norm();
					auto temp = Tkv.dot(PtoXpV);
					if (temp > 1) temp = 1;
					theta = acos(temp);
					if (theta > TEMP_PI / 2) theta = TEMP_PI - theta;

					for (int i2 = 0; i2 < controlNum; i2++)
					{
						for (int j = 0; j < controlNum; j++)
						{
							double fp = tempcoffm(i2, j) * cos(theta) * weight;
							ehm(i2, j) += fp;
							ehm(i2 + controlNum, j + controlNum) += fp;
						}
						ehv[i2] += coffv[i2] * points[i].x() * cos(theta) * weight;
						ehv[i2 + controlNum] += coffv[i2] * points[i].y() * cos(theta) * weight;
					}
				}
				// ==========================

				// the Tk part of equation (10) in the paper
				double fxx = Tkv.x() * Tkv.x();
				double fyy = Tkv.y() * Tkv.y();
				double fxy = Tkv.x() * Tkv.y();
				if (!sign)
				{
					d = -d;
					VectorXd tempv1 = (coffv) * (d / (d - rho)) * (fxx * points[i].x() + fxy * points[i].y());
					VectorXd tempv2 = (coffv) * (d / (d - rho)) * (fyy * points[i].y() + fxy * points[i].x());
					for (int i2 = 0; i2 < controlNum; i2++)
					{
						for (int j = 0; j < controlNum; j++)
						{
							double fp = (d / (d - rho)) * tempcoffm(i2, j) * (1 - cos(theta));
							ehm(i2, j) += fxx * fp;
							ehm(i2, j + controlNum) += fxy * fp;
							ehm(i2 + controlNum, j) += fxy * fp;
							ehm(i2 + controlNum, j + controlNum) += fyy * fp;
						}
						ehv[i2] += tempv1[i2] * (1 - cos(theta));
						ehv[i2 + controlNum] += tempv2[i2] * (1 - cos(theta));
					}
				}
				// ==========================

				// the Nk part of equation (10) in the paper
				fxx = Nkv.x() * Nkv.x();
				fyy = Nkv.y() * Nkv.y();
				fxy = Nkv.x() * Nkv.y();
				VectorXd tempv1 = (coffv) * (fxx * points[i].x() + fxy * points[i].y());
				VectorXd tempv2 = (coffv) * (fyy * points[i].y() + fxy * points[i].x());

				for (int i2 = 0; i2 < controlNum; i2++)
				{
					for (int j = 0; j < controlNum; j++)
					{
						double fp = tempcoffm(i2, j) * (1 - cos(theta));
						if (fp > 0)
						{
							int a = 0;
						}
						ehm(i2, j) += fxx * fp;
						ehm(i2, j + controlNum) += fxy * fp;
						ehm(i2 + controlNum, j) += fxy * fp;
						ehm(i2 + controlNum, j + controlNum) += fyy * fp;
					}
					ehv[i2] += tempv1[i2] * (1 - cos(theta));
					ehv[i2 + controlNum] += tempv2[i2] * (1 - cos(theta));
				}
				// ==========================

				// the Normal Part 
				// require the tangent of foot point othorgonal to the normal of the test point
				// here, tha tangent Tk is viewed as a variable
				Vector2d Norv = ptNormals[i].normalized();
				fxx = Norv.x() * Norv.x();
				fyy = Norv.y() * Norv.y();
				fxy = Norv.x() * Norv.y();
				VectorXd coffv_nor = spline->getCoffe_tangent_openCurve(parameters[i]);

				MatrixXd tempcoffm_nor(controlNum, 1);
				for (int ij = 0; ij < controlNum; ij++) tempcoffm_nor(ij, 0) = coffv_nor[ij];
				MatrixXd tempcoffm_nor1 = tempcoffm_nor * (tempcoffm_nor.transpose());
				double weight_nor = 1; // weight for "dot(tangent, normal) = 0"

				for (int i2 = 0; i2 < controlNum; i2++) {
					for (int j = 0; j < controlNum; j++) {
						// double fp = tempcoffm_nor(i2, j) * (1 - cos(theta));
						double fp = tempcoffm_nor1(i2, j) * weight_nor;
						ehm(i2, j) += fxx * fp;
						ehm(i2, j + controlNum) += fxy * fp;
						ehm(i2 + controlNum, j) += fxy * fp;
						ehm(i2 + controlNum, j + controlNum) += fyy * fp;
					}
				}
				// ===================== SD error function ===================================
			}

			//solve the function fm * X = ehv2
			MatrixXd fm = ehm * 0.5 + pm * alpha + sm * gama;
			VectorXd ehv2 = ehv * 0.5;
			VectorXd resultxy = fm.jacobiSvd(Eigen::ComputeThinU | ComputeThinV).solve(ehv2);

			// update the curve from the derived control points
			for (int i = 0; i < controlNum; i++)
				controlPs[i] = Vector2d(resultxy[i], resultxy[i + controlNum]);
			spline->setNewControl_openCurve(controlPs);

			double fsd_next = spline->findFootPrint_openCurve(points, parameters);
			// check if converged
			if (abs(fsd_next - fsd) < 1e-5) { repeatTimes++; }
			else { repeatTimes = 0; }

			if (repeatTimes > 2) break;

			// std::cout << "iter Num = " << iterNum << "; Error = " << fsd_next << "; repeatTimes = " << repeatTimes << " ; eplison = " << eplison << std::endl;

			++iterNum;
			fsd = fsd_next;
		}

		return fsd;
	}


	void pcaAndFindExtremes(const vector<Vector2d>& points, int& minPtID, int& maxPtID) {

		// Step 1: Compute the mean of the points
		Vector2d mean = Vector2d::Zero();
		for (const auto& point : points) {
			mean += point;
		}
		mean /= points.size();

		// Step 2: Center the data and compute the covariance matrix
		MatrixXd centeredPoints(points.size(), 2);
		for (size_t i = 0; i < points.size(); ++i) {
			centeredPoints.row(i) = points[i] - mean;
		}
		Matrix2d covariance = centeredPoints.adjoint() * centeredPoints / double(points.size() - 1);

		// Step 3: Compute eigenvectors and eigenvalues
		SelfAdjointEigenSolver<Matrix2d> solver(covariance);
		auto eigenvalues = solver.eigenvalues();
		auto eigenvectors = solver.eigenvectors();

		// Identify the principal eigenvector (largest eigenvalue)
		int principalIndex = eigenvalues(0) > eigenvalues(1) ? 0 : 1;
		Vector2d principalVector = eigenvectors.col(principalIndex);

		// Step 4: Project points onto the principal vector and find extremes
		double minProjection = numeric_limits<double>::infinity(), maxProjection = -numeric_limits<double>::infinity();
		Vector2d minPoint, maxPoint;
		for (int i = 0; i < points.size(); i++) {
			auto point = points[i];
			double projection = (point - mean).dot(principalVector);
			if (projection < minProjection) {
				minProjection = projection;
				minPoint = point;
				minPtID = i;
			}
			if (projection > maxProjection) {
				maxProjection = projection;
				maxPoint = point;
				maxPtID = i;
			}
		}
	}


	int farthestPointSampling(const vector<Vector2d>& points, const vector<int>& labeledIndices) {
		int farthestPointIndex = -1;
		double maxMinDistance = -1;

		// Iterate through all points
		for (size_t i = 0; i < points.size(); ++i) {
			double minDistance = numeric_limits<double>::infinity();

			// Compute distance to closest labeled point
			for (int labeledIndex : labeledIndices) {
				double dist = (points[i] - points[labeledIndex]).squaredNorm();
				if (dist < minDistance) {
					minDistance = dist;
				}
			}

			// Check if this point is the farthest from any labeled point
			if (minDistance > maxMinDistance) {
				maxMinDistance = minDistance;
				farthestPointIndex = static_cast<int>(i);
			}
		}

		return farthestPointIndex;
	}

	
	double FitCurveByFarSampling_normal(
		const vector<Vector2d>& points,
		const vector<Vector2d>& ptNormals,
		CubicBSplineCurve& curve,
		int controlNum /* = 8 */,
		int maxIterNum  /*= 30 */,
		double alpha /* = 0.002 */,
		double gama /* = 0.002 */,
		double eplison /* = 0.0001 */,
		vector<int>& outLabeledIDs) {

		// a new algorihtm to fit a 2d point set by gradually sampling the vertices
		// also, the error function consider the orthogonality between tangent and the normal of the test points

		vector<int> labeledIDs;

		// first perform pca on this point set to find the extreme ponits
		int minPtID, maxPtID;
		pcaAndFindExtremes(points, minPtID, maxPtID);
		labeledIDs.push_back(minPtID);
		labeledIDs.push_back(maxPtID);
		int farthestPt = farthestPointSampling(points, labeledIDs);
		labeledIDs.push_back(farthestPt);

		vector<Vector2d> labeledPts;
		for (int j = 0; j < labeledIDs.size(); j++) {
			labeledPts.push_back(points[labeledIDs[j]]);
		}
		vector<Vector2d> labeledPtNormals;
		for (int j = 0; j < labeledIDs.size(); j++) {
			labeledPtNormals.push_back(ptNormals[labeledIDs[j]]);
		}

		vector<Vector2d> controlPs = initCtrlPtsFrom3Pts_openCurve(labeledPts, controlNum);
		curve.setNewControl_openCurve(controlPs);

		// then, a function to gradually add the farthest sampling max(min(pt to existing points))
		// maxIterNum = points.size();
		// maxIterNum = 10;
		double error = -1;
		std::chrono::duration<double> elapsed2;
		for (int iter = 0; iter < maxIterNum; iter++)
		{
			int farthestPt = farthestPointSampling(points, labeledIDs);
			labeledIDs.push_back(farthestPt);
			labeledPts.push_back(points[farthestPt]);
			labeledPtNormals.push_back(ptNormals[farthestPt]);

			// take the previous control points as the initialization, fit a new curve, find the error
			error = apply_givenIni_normal(labeledPts, labeledPtNormals, curve, controlNum, 5, alpha, gama, eplison, controlPs);

			vector<Vector2d> newControlPs = curve.getControls();
			double dis = 0.0;
			for (int k = 0; k < newControlPs.size(); k++) {
				dis += std::pow((newControlPs[k] - controlPs[k]).norm(), 2);
			}
			dis = std::pow(dis, 0.5);
			controlPs = newControlPs;

			// cout << " farthestPt = " << farthestPt << std::endl;
			// cout << "dis = " << dis << std::endl;
			if (dis < 1e-3 || iter == maxIterNum - 1) {
				// std::cout << "stop at iteration: " << iter << std::endl;
				// std::cout << "error : " << error << std::endl;
				// std::cout << "dis : " << dis << std::endl;
				// std::cout << "maxIterNum : " << maxIterNum << std::endl;
				// std::cout << " iteration num for this fitting is " << iter << "; runtime for fitting " << elapsed2.count() <<  std::endl;
				break;
			}
		}
		std::vector< std::pair<int, double> > parameters;
		double error_allPts = curve.findFootPrint_openCurve(points, parameters);

		outLabeledIDs = labeledIDs;
		return error_allPts;
	}



	// get the quad corners and boundaries of a input mesh
	std::vector<std::vector<Eigen::Vector3d>> SplitMeshBoundary(
		const Eigen::MatrixXd& V,
		const Eigen::MatrixXi& F,
		std::vector <int>& cornerIds) {

		// This functions gets the boundary curves and corners of a quad mesh

		std::vector<std::vector<Eigen::Vector3d>> resultCurves;
		std::vector<std::vector<int>> resultCurveIds;
		Eigen::VectorXi boundaryLoop;
		igl::boundary_loop(F, boundaryLoop);

		// for (int i = 0; i < boundaryLoop.rows(); i++) {cout << boundaryLoop[i] << endl;}

		if (boundaryLoop.size() == 0) {
			return resultCurves; // Early exit if no boundary
		}

		// Get the boundary polyline
		std::vector<Eigen::Vector3d> polyline;
		for (int i = 0; i < boundaryLoop.size(); ++i) {
			polyline.push_back(V.row(boundaryLoop[i]));
		}

		// Find corners based on angles
		std::vector<int> splitIndices; // Always include first point
		std::vector<double> angles;
		for (int i = 0; i < polyline.size(); ++i) {
			Eigen::Vector3d prev = polyline[(i - 1 + polyline.size()) % polyline.size()] - polyline[i];
			Eigen::Vector3d next = polyline[(i + 1) % polyline.size()] - polyline[i];
			prev.normalize();
			next.normalize();
			angles.push_back(TEMP_PI - acos(prev.dot(next)));
			// cout << "vertex id = " << boundaryLoop[i] << "; angle = " << TEMP_PI - acos(prev.dot(next)) << endl;
		}

		//std::vector<double> averagedAngles;
		//int nA = angles.size();
		//for (int i = 0; i < nA; ++i) {
		//	double sum = angles[(i - 2 + nA) % nA] + angles[(i - 1 + nA) % nA] + angles[i] + angles[(i + 1) % nA] + angles[(i + 2) % nA];
		//	averagedAngles.push_back(sum / 5.0);
		//}

		// get the index with sorted angles
		auto oriAngle(angles);
		std::vector<size_t> indices(angles.size());
		std::iota(indices.begin(), indices.end(), 0);
		std::sort(indices.begin(), indices.end(),
			[&angles](size_t i1, size_t i2) {
				return angles[i1] > angles[i2];
			});


		for (int i = 0; i < indices.size(); ++i) {
			// get the vertex with the i-th largest angle
			int index = indices[i];
			bool isTooClose = false;
			// if this vertex is too close to some existing boundaries, continue
			for (int i = 0; i < cornerIds.size(); i++) {
				if ((V.row(cornerIds[i]) - V.row(index)).norm() < 0.01 * igl::bounding_box_diagonal(V)) { isTooClose = true; }
			}
			if (isTooClose) continue;

			cornerIds.push_back(index);
			if (cornerIds.size() == 4) break;
		}

		for (int i = 0; i < polyline.size(); ++i) {
			if (std::find(cornerIds.begin(), cornerIds.end(), i) != cornerIds.end()) {
				splitIndices.push_back(i);
			}
		}
		cornerIds = splitIndices;

		// Split polyline at corners
		for (size_t i = 0; i < splitIndices.size(); ++i) {
			int startIdx = splitIndices[i];
			int endIdx = splitIndices[(i + 1) % splitIndices.size()];


			std::vector<Eigen::Vector3d> segment;
			std::vector<int> segmentIds;
			if (startIdx < endIdx) {
				for (int j = startIdx; j <= endIdx; ++j) {
					segment.push_back(polyline[j]);
					segmentIds.push_back(boundaryLoop[j]);
				}
				resultCurves.push_back(segment);
				resultCurveIds.push_back(segmentIds);
			}
			else {
				for (int j = startIdx; j < polyline.size(); ++j) {
					segment.push_back(polyline[j]);
					segmentIds.push_back(j);
				}
				for (int j = 0; j <= endIdx; ++j) {
					segment.push_back(polyline[j]);
					segmentIds.push_back(j);
				}
				resultCurves.push_back(segment);
				resultCurveIds.push_back(segmentIds);
			}
		}

		return resultCurves;
	}


	void getSortedBoundariesAndCorners(
		const Eigen::MatrixXd& V, // input: mesh vertices
		const Eigen::MatrixXi& F, // input: mesh faces
		const std::vector <Eigen::Vector3d>& patchCorners,
		std::vector<Eigen::Vector3d>& sortedMeshCorners,
	    std::vector < std::vector<Eigen::Vector3d> >& sortedMeshBoundaries
		) {

		// first split the mesh to get the boundaries and corners 
		std::vector <int> cornerIds;
		std::vector<std::vector<Eigen::Vector3d>> meshBoundaries = SplitMeshBoundary(V, F, cornerIds);
		std::vector <Eigen::Vector3d> meshCorners;
		for (int i = 0; i < 4; i++) { meshCorners.push_back(meshBoundaries[i][0]); }
		// for (int i = 0; i < cornerIds.size(); i++) { cout << "corner index = " << cornerIds[i] << endl; }

		// get the four corners of the rotational patch
		//  3 ----- 2
		//  |       |
		//  |       |
		//  0 ----- 1  (patch corner order, we will manipulate the mesh corner to follow this order)
		// std::vector <Eigen::Vector3d> patchCorners;
	/*	patchCorners.push_back(rotatePointAroundAxis(bSplinePtsOnSpatialPlane.row(0), AxisVector, minArcAngle, pointP));
		patchCorners.push_back(rotatePointAroundAxis(bSplinePtsOnSpatialPlane.row(0), AxisVector, maxArcAngle, pointP));
		patchCorners.push_back(rotatePointAroundAxis(bSplinePtsOnSpatialPlane.row(bSplinePtsOnSpatialPlane.rows() - 1), AxisVector, maxArcAngle, pointP));
		patchCorners.push_back(rotatePointAroundAxis(bSplinePtsOnSpatialPlane.row(bSplinePtsOnSpatialPlane.rows() - 1), AxisVector, minArcAngle, pointP));*/

		// find correspondence between the patch and mesh (need to consider flip)
		int correspondence = -1;
		double minDisSum = 100000000.0;
		std::vector <Eigen::Vector3d> rev_meshCorners = meshCorners;
		for (int k = 0; k < meshCorners.size(); k++) { rev_meshCorners[k] = meshCorners[3 - k]; }
		std::vector<std::vector<Eigen::Vector3d>> rev_meshBoundaries = meshBoundaries;
		for (int k = 0; k < meshCorners.size(); k++) { rev_meshBoundaries[k] = meshBoundaries[3 - k]; }

		for (int i = 0; i < 4; i++) {
			double thisDisSum = 0;
			for (int j = 0; j < 4; j++) {
				thisDisSum += (patchCorners[j] - meshCorners[(i + j) % 4]).squaredNorm();
			}
			if (thisDisSum < minDisSum) { correspondence = i; minDisSum = thisDisSum; }
			// cout << "error = " << thisDisSum << endl;

			//consider flip
			thisDisSum = 0;
			for (int j = 0; j < 4; j++) {
				thisDisSum += (patchCorners[j] - rev_meshCorners[(i + j) % 4]).squaredNorm();
			}
			if (thisDisSum < minDisSum) { correspondence = 100 + i; minDisSum = thisDisSum; }
			// cout << "error_reverse = " << thisDisSum << endl;
		}
		// cout <<  "correspondence = " << correspondence << endl;
		// std::vector <Eigen::Vector3d> sortedMeshCorners; // this order corresponds with the patch corners
		// std::vector<std::vector<Eigen::Vector3d>>  sortedMeshBoundaries;
		if (correspondence < 99) {
			for (int i = 0; i < 4; i++) {
				sortedMeshCorners.push_back(meshCorners[(i + correspondence) % 4]);
				sortedMeshBoundaries.push_back(meshBoundaries[(i + correspondence) % 4]);
			}
		}
		else {
			for (int i = 0; i < 4; i++) {
				sortedMeshCorners.push_back(rev_meshCorners[(i + correspondence - 100) % 4]);
				sortedMeshBoundaries.push_back(rev_meshBoundaries[(i + correspondence + 1 - 100) % 4]);
			}
		}
	}


	// functions for auto differation
	std::vector<B<double>> BcrossProduct(const std::vector<B<double>>& v1, const std::vector<B<double>>& v2) {
		if (v1.size() != 3 || v2.size() != 3) {
			throw std::invalid_argument("Both vectors must have exactly three elements.");
		}

		std::vector<B<double>> result(3);
		result[0] = v1[1] * v2[2] - v1[2] * v2[1];
		result[1] = v1[2] * v2[0] - v1[0] * v2[2];
		result[2] = v1[0] * v2[1] - v1[1] * v2[0];

		return result;
	}

	B<double> BinnerProduct(const std::vector<B<double>>& v1, const std::vector<B<double>>& v2) {
		if (v1.size() != 3 || v2.size() != 3) {
			throw std::invalid_argument("Both vectors must have exactly three elements.");
		}

		return v1[0] * v2[0] + v1[1] * v2[1] + v1[2] * v2[2];
	}

	B<double> BNorm(const std::vector<B<double>>& v1) {
		return sqrt(v1[1] * v1[1] + v1[2] * v1[2] + v1[3] * v1[3]);
	}

	B<double> BSquaredNorm(const std::vector<B<double>>& v1) {
		return v1[0] * v1[0] + v1[1] * v1[1] + v1[2] * v1[2];
	}

	std::vector<B<double>> Bmultiply(const std::vector<B<double>>& v1, const B<double> a) {
		std::vector<B<double>> result(3);
		result[0] = v1[0] * a;
		result[1] = v1[1] * a;
		result[2] = v1[2] * a;
		return result;
	}

	std::vector<B<double>> Bmultiply(const B<double> a, const std::vector<B<double>>& v1) {
		std::vector<B<double>> result(3);
		result[0] = v1[0] * a;
		result[1] = v1[1] * a;
		result[2] = v1[2] * a;
		return result;
	}

	std::vector<B<double>> Bmultiply(const double a, const std::vector<B<double>>& v1) {
		std::vector<B<double>> result(3);
		result[0] = v1[0] * a;
		result[1] = v1[1] * a;
		result[2] = v1[2] * a;
		return result;
	}

	std::vector<B<double>> Badd(const std::vector<B<double>>& v1, const std::vector<B<double>>& v2)
	{
		std::vector<B<double>> result(3);
		result[0] = v1[0] + v2[0];
		result[1] = v1[1] + v2[1];
		result[2] = v1[2] + v2[2];
		return result;
	}

	std::vector<B<double>> Bminus(const std::vector<B<double>>& v1, const std::vector<B<double>>& v2)
	{
		std::vector<B<double>> result(3);
		result[0] = v1[0] - v2[0];
		result[1] = v1[1] - v2[1];
		result[2] = v1[2] - v2[2];
		return result;
	}

	std::vector<B<double>> calculateBSplinePoint(const std::vector<B<double>>& controlPoints, double t) {

		// Select control points for the segment, assuming P0, P1, P2, P3 for simplicity
		if (t == controlPoints.size() / 3.0 - 3) t = controlPoints.size() / 3.0 - 3 - 1e-7;
		std::vector<B<double>> P0({ controlPoints[floor(t) * 3], controlPoints[floor(t) * 3 + 1], controlPoints[floor(t) * 3 + 2] });
		std::vector<B<double>> P1({ controlPoints[floor(t) * 3 + 3], controlPoints[floor(t) * 3 + 4], controlPoints[floor(t) * 3 + 5] });
		std::vector<B<double>> P2({ controlPoints[floor(t) * 3 + 6], controlPoints[floor(t) * 3 + 7], controlPoints[floor(t) * 3 + 8] });
		std::vector<B<double>> P3({ controlPoints[floor(t) * 3 + 9], controlPoints[floor(t) * 3 + 10], controlPoints[floor(t) * 3 + 11] });

		// Calculate the weights for each control point based on t
		t = t - floor(t);
		double w0 = ((-t + 3) * t - 3) * t + 1;
		double w1 = (((3 * t - 6) * t + 0) * t + 4);
		double w2 = ((-3 * t + 3) * t + 3) * t + 1;
		double w3 = t * t * t;
		w0 /= 6.0; w1 /= 6.0; w2 /= 6.0; w3 /= 6.0;

		// Calculate the point on the curve at parameter t
		std::vector<B<double>> point = Badd(Badd(Badd(Bmultiply(P0, w0), Bmultiply(P1, w1)), Bmultiply(P2, w2)), Bmultiply(P3, w3));

		return point;
	}

	Eigen::Vector3d calculateBSplinePoint(const std::vector<Eigen::Vector3d>& controlPoints, double t) {
		// Select control points for the segment, assuming P0, P1, P2, P3 for simplicity
		if (t == controlPoints.size() - 3) t = controlPoints.size() - 3 - 1e-7;
		Eigen::Vector3d P0 = controlPoints[floor(t)];
		Eigen::Vector3d P1 = controlPoints[floor(t) + 1];
		Eigen::Vector3d P2 = controlPoints[floor(t) + 2];
		Eigen::Vector3d P3 = controlPoints[floor(t) + 3];

		// Calculate the weights for each control point based on t
		t = t - floor(t);
		double w0 = ((-t + 3) * t - 3) * t + 1;
		double w1 = (((3 * t - 6) * t + 0) * t + 4);
		double w2 = ((-3 * t + 3) * t + 3) * t + 1;
		double w3 = t * t * t;

		// Normalize weights (they should sum to 6, based on the basis matrix derivation)
		w0 /= 6.0; w1 /= 6.0; w2 /= 6.0; w3 /= 6.0;

		// Calculate the point on the curve at parameter t
		Eigen::Vector3d point = P0 * w0 + P1 * w1 + P2 * w2 + P3 * w3;

		return point;
	}

	std::vector<B<double>> calculateBSplineFirstDerivative(const std::vector<B<double>>& controlPoints, double t) {
		if (t == controlPoints.size() / 3.0 - 3) t = controlPoints.size() / 3.0 - 3 - 1e-7;
		std::vector<B<double>> P0({ controlPoints[floor(t) * 3], controlPoints[floor(t) * 3 + 1], controlPoints[floor(t) * 3 + 2] });
		std::vector<B<double>> P1({ controlPoints[floor(t) * 3 + 3], controlPoints[floor(t) * 3 + 4], controlPoints[floor(t) * 3 + 5] });
		std::vector<B<double>> P2({ controlPoints[floor(t) * 3 + 6], controlPoints[floor(t) * 3 + 7], controlPoints[floor(t) * 3 + 8] });
		std::vector<B<double>> P3({ controlPoints[floor(t) * 3 + 9], controlPoints[floor(t) * 3 + 10], controlPoints[floor(t) * 3 + 11] });

		t = t - floor(t);
		double w0 = -3 * t * t + 6 * t - 3;
		double w1 = 9 * t * t - 12 * t;
		double w2 = -9 * t * t + 6 * t + 3;
		double w3 = 3 * t * t;
		w0 /= 6.0; w1 /= 6.0; w2 /= 6.0; w3 /= 6.0;

		return (Badd(Badd(Badd(Bmultiply(P0, w0), Bmultiply(P1, w1)), Bmultiply(P2, w2)), Bmultiply(P3, w3)));
	}

	std::vector<B<double>> calculateBSplineSecondDerivative(const std::vector<B<double>>& controlPoints, double t) {
		if (t == controlPoints.size() / 3.0 - 3) t = controlPoints.size() / 3.0 - 3 - 1e-7;
		std::vector<B<double>> P0({ controlPoints[floor(t) * 3], controlPoints[floor(t) * 3 + 1], controlPoints[floor(t) * 3 + 2] });
		std::vector<B<double>> P1({ controlPoints[floor(t) * 3 + 3], controlPoints[floor(t) * 3 + 4], controlPoints[floor(t) * 3 + 5] });
		std::vector<B<double>> P2({ controlPoints[floor(t) * 3 + 6], controlPoints[floor(t) * 3 + 7], controlPoints[floor(t) * 3 + 8] });
		std::vector<B<double>> P3({ controlPoints[floor(t) * 3 + 9], controlPoints[floor(t) * 3 + 10], controlPoints[floor(t) * 3 + 11] });

		t = t - floor(t);
		double w0 = (-6 * t + 6);
		double w1 = (18 * t - 12);
		double w2 = (-18 * t + 6);
		double w3 = (6 * t);
		w0 /= 6.0; w1 /= 6.0; w2 /= 6.0; w3 /= 6.0;

		return (Badd(Badd(Badd(Bmultiply(P0, w0), Bmultiply(P1, w1)), Bmultiply(P2, w2)), Bmultiply(P3, w3)));
	}

	B<double> objFunc_smoothness(std::vector<B<double>>& controlPoints) {
		double t1 = controlPoints.size() / 3.0 - 3;
		double t0 = 0.0;
		int n = 100;

		B<double> length_1 = 0.0;
		double dt = (t1 - t0) / (double)n;
		for (int i = 0; i < n; ++i) {
			double t = t0 + i * dt;
			B<double> speedAtStart = BSquaredNorm(calculateBSplineFirstDerivative(controlPoints, t));
			B<double> speedAtEnd = BSquaredNorm(calculateBSplineFirstDerivative(controlPoints, t + dt));
			length_1 += (speedAtStart + speedAtEnd) * 0.5 * dt;
			// cout << "t = " << t << "; length_1 = " << length_1.val() << endl;
		}

		B<double> length_2 = 0.0;
		for (int i = 0; i < n; ++i) {
			double t = t0 + i * dt;
			B<double> speedAtStart = BSquaredNorm(calculateBSplineSecondDerivative(controlPoints, t));
			B<double> speedAtEnd = BSquaredNorm(calculateBSplineSecondDerivative(controlPoints, t + dt));
			length_2 += (speedAtStart + speedAtEnd) * 0.5 * dt;
			// cout << "t = " << t << "; length_2 = " << length_2.val() << endl;
		}
		return (length_1 + length_2);
	}

	Eigen::Vector3d closestPointToPolyline(
		const Eigen::Vector3d& testPoint,
		const std::vector<Eigen::Vector3d>& polyline) {

		// the obj function regarding smoothness for auto differation (FADBAD++) 

		// get the cloest point of a test point to a polyline
		double minDistance = std::numeric_limits<double>::max();
		Eigen::Vector3d closestPoint;

		for (size_t i = 0; i < polyline.size() - 1; ++i) {
			Eigen::Vector3d a = polyline[i];
			Eigen::Vector3d b = polyline[i + 1];
			Eigen::Vector3d ab = b - a;
			Eigen::Vector3d ap = testPoint - a;

			// Project point onto ab, computing parameterized position d(t) = a + t*(b - a)
			double t = ap.dot(ab) / ab.dot(ab);

			// Ensure t falls within the line segment
			t = std::max(0.0, std::min(1.0, t));
			Eigen::Vector3d currentClosestPoint = a + ab * t;

			double distance = (testPoint - currentClosestPoint).norm();

			if (distance < minDistance) {
				minDistance = distance;
				closestPoint = currentClosestPoint;
			}
		}

		return closestPoint;
	}

	B<double> objFunc_closeness(const std::vector<B<double>>& ctrlPts,
		const B<double>& u,
		const B<double>& v,
		const std::vector<B<double>>& targetPt) {

		// the obj function regarding closeness for auto differation (FADBAD++) 

		// all control points
		std::vector<B<double>> ctrlPts_profile;
		std::vector<B<double>> ctrlPts_arc;
		for (int i = 0; i < ctrlPts.size(); i++) {
			if (i < ctrlPts.size() - 9) { ctrlPts_profile.push_back(ctrlPts[i]); }
			else { ctrlPts_arc.push_back(ctrlPts[i]); }
		}

		std::vector<B<double>> Parc1 = std::vector<B<double>>{ ctrlPts_arc[0], ctrlPts_arc[1], ctrlPts_arc[2] };
		std::vector<B<double>> Parc2 = std::vector<B<double>>{ ctrlPts_arc[3], ctrlPts_arc[4], ctrlPts_arc[5] };
		std::vector<B<double>> Parc3 = std::vector<B<double>>{ ctrlPts_arc[6], ctrlPts_arc[7], ctrlPts_arc[8] };

		// Pre-compute trigonometric values for arc rotation
		std::vector<B<double>> AC = Bminus(Parc3, Parc1);
		std::vector<B<double>> AB = Bminus(Parc2, Parc1);
		std::vector<B<double>> normalV = BcrossProduct(AB, AC);
		std::vector<B<double>> toCircumsphereCenter =
			Bmultiply(Badd(Bmultiply(BcrossProduct(normalV, AB), BSquaredNorm(AC)), Bmultiply(BcrossProduct(AC, normalV), BSquaredNorm(AB))), pow(BSquaredNorm(normalV), -1) * 0.5);
		std::vector<B<double>> center = Badd(Parc1, toCircumsphereCenter);

		// Calculate the dot product and the inscribed angle
		B<double> arcAngle = acos(BinnerProduct(Bminus(center, Parc1), Bminus(center, Parc3)) * pow(BSquaredNorm(Bminus(center, Parc1)), -0.5) * pow(BSquaredNorm(Bminus(center, Parc3)), -0.5));

		// Generate the surface by rotating the Bezier curve along the arc
		B<double> angle = arcAngle * u;

		// get b-spline point, here v is not the real v, but with respect to the length.
		std::vector<B<double>> bsplinePt = calculateBSplinePoint(ctrlPts_profile, v.val());

		// get each test point
		std::vector<B<double>> vectorFromCenterToPoint = Bminus(bsplinePt, center);
		std::vector<B<double>> rotationAxis = Bmultiply(BcrossProduct(AB, AC), pow(BSquaredNorm(BcrossProduct(AB, AC)), -0.5));

		std::vector<B<double>> crossProduct = BcrossProduct(rotationAxis, vectorFromCenterToPoint);
		B<double> dotProduct = BinnerProduct(rotationAxis, vectorFromCenterToPoint);

		std::vector<B<double>> finalPoint = Badd(Badd(Badd(center, Bmultiply(vectorFromCenterToPoint, cos(angle))),
			Bmultiply(crossProduct, sin(angle))), Bmultiply(rotationAxis, dotProduct * (1 - cos(angle))));

		B<double> thisError = BSquaredNorm(Bminus(finalPoint, targetPt));

		return thisError;
	}

	


};