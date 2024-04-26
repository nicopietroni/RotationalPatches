
#include "cubic_b_spline.h"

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

	void SplineCurveFitting::splitAtCorners(
		const vector<int>& boundaryVertices,
		const vector<int>& corners,
		vector<vector<int>>& segments);

	void SplineCurveFitting::findCornerVertices(
		const MatrixXd& V,
		const MatrixXi& F,
		vector<int>& cornerVertices,
		const double angleThreshold,
		VectorXi boundary);

	Eigen::Matrix4d buildTransformMatrix(
		const Eigen::Vector3d& a,
		const Eigen::Vector3d& b,
		const Eigen::Vector3d& c,
		const Eigen::Vector3d& o);

	Eigen::MatrixXd TransformPointsToLocalSystem(
		const Eigen::MatrixXd& projectedPts,
		const Eigen::Vector3d& pointP,
		const Eigen::Vector3d& AxisVector);

	Eigen::MatrixXd SplineCurveFitting::TransformPointsToGlobalSystem(
		const Eigen::MatrixXd& projectedPts,
		const Eigen::Vector3d& pointP,
		const Eigen::Vector3d& AxisVector);

	Eigen::Vector3d FindClosestPointOnLine(
		const Eigen::Vector3d& testPt,
		const Eigen::Vector3d& linePt1,
		const Eigen::Vector3d& linePt2);

	Eigen::MatrixXd SplineCurveFitting::CalculateProjectedPoints(
		const Eigen::MatrixXd& V,
		const Eigen::MatrixXi& F,
		const Eigen::Vector3d& pointP,
		const Eigen::Vector3d& AxisVector);

	void SplineCurveFitting::unitizeMeshBoundingBox(
		Eigen::MatrixXd& V,
		Eigen::MatrixXi& F);

	double apply( const vector<Vector2d>& points, 
		CubicBSplineCurve& curve,
		int controlNum  = 28,
		int maxIterNum = 30, 
		double alpha  = 0.002,
		double beta = 0.005,  // 0.005	     
		double eplison = 0.0001,
		EInitType initType = SPHERE_INIT);

	
	void FindBestFitCircle(const std::vector<Eigen::Vector2d>& points,
		double& xc,
		double& yc,
		double& R,
		double& minAngle,
		double& maxAngle);

	void SplineCurveFitting::reverse_normals(
		Eigen::MatrixXd& V,
		Eigen::MatrixXi& F,
		Eigen::MatrixXd& N);

	void SplineCurveFitting::findMinGeneralizedEigenvalue(
		const Eigen::MatrixXd& N,
		const Eigen::MatrixXd& D,
		double& minEigenvalue,
		Eigen::VectorXd& eigenvector,
		Eigen::Vector3d& maxminEigenValues);

	Eigen::Vector3d SplineCurveFitting::FindPointOnLine(
		const Eigen::Vector3d& d,
		const Eigen::Vector3d& m);

	double SplineCurveFitting::getMinAxis(
		const Eigen::MatrixXd& V,
		const Eigen::MatrixXi& F,
		const Eigen::MatrixXd N,
		Eigen::Vector3d& pointP,
		Eigen::Vector3d& AxisVector,
		Eigen::Vector3d& maxminEigenValues);

	void SplineCurveFitting::getAllAxis(
		const Eigen::MatrixXd& V,
		const Eigen::MatrixXi& F,
		const Eigen::MatrixXd N,
		Eigen::MatrixXd& axisPoints,
		Eigen::MatrixXd& AxisVectors,
		Eigen::Vector3d& allEigenValues);

	void SplineCurveFitting::ExtractArcRangle(
		const Eigen::MatrixXd& V,
		double& minAngle,
		double& maxAngle,
		Eigen::Vector3d& AxisAnchorPt,
		Eigen::Vector3d& AxisVector);

	void SplineCurveFitting::createRotationalPatch(
		Eigen::MatrixXd& profileCurveMatrix,
		const Eigen::Vector3d& axisAnchor,
		const Eigen::Vector3d& axisVector,
		double minAngle,
		double maxAngle,
		Eigen::MatrixXd& V,
		Eigen::MatrixXi& F);

	void SplineCurveFitting::FitCurveByFarSampling(
		const vector<Vector2d>& points,
		CubicBSplineCurve& curve,
		int controlNum,
		int maxIterNum,
		double alpha,
		double gama,
		double eplison,
		vector<int>& outLabeledIDs);

	double SplineCurveFitting::FitCurveByFarSampling_normal(
		const vector<Vector2d>& points,
		const vector<Vector2d>& ptNormals,
		CubicBSplineCurve& curve,
		int controlNum /* = 8 */,
		int maxIterNum  /*= 30 */,
		double alpha /* = 0.002 */,
		double gama /* = 0.002 */,
		double eplison /* = 0.0001 */,
		vector<int>& outLabeledIDs);

	std::vector<int> SplineCurveFitting::compute_n_ring_face_neighbors(
		const Eigen::MatrixXi& F, // Faces of the mesh
		int face_id,              // The face to start from
		int n                     // The "n" in n-ring
	);

private:
	// initial control points
	void initControlPoint( const vector<Vector2d>& points, 
		vector<Vector2d>& controlPs,
		int controlNum,
		EInitType initType);

	void initControlPoint_openCurve(const vector<Vector2d>& points,
		vector<Vector2d>& controlPs,
		int controlNum,
		EInitType initType);
};