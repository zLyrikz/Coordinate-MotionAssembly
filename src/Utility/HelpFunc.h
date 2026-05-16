///////////////////////////////////////////////////////
//HelpFunc.h
//
// Additional Functions
//
// Created by Rulin Chen on 2022/04/26.
//
////////////////////////////////////////////////////////

#ifndef HELP_FUNC_H
#define HELP_FUNC_H


#include <vector>
//#include <cmath>
#include <optional>

#include <Eigen/Core>
#include <Eigen/SparseCore>
//#include <Eigen/SVD>

#include <OpenMesh/Core/Mesh/PolyMesh_ArrayKernelT.hh>
#include <OpenMesh/Core/Mesh/TriMesh_ArrayKernelT.hh>

//#include <autodiff/forward/dual.hpp>
#include <autodiff/reverse/var.hpp>
#include <autodiff/reverse/var/eigen.hpp>

//#include <Discregrid/All>

#include "Disassembly/VelocityData.h"
#include "Mesh/PolyMesh.h"
//#include "Utility/dbg.h"
//#include "Utility/HelpFunc_Internal.h"

//#include <libShapeOp/src/Solver.h>
//#include <libShapeOp/src/Constraint.h>

#include <CGAL/Simple_cartesian.h>
#include <CGAL/Surface_mesh.h>

typedef CGAL::Simple_cartesian<double> Kernel;
typedef CGAL::Surface_mesh<Kernel::Point_3> SurfaceMesh;


typedef OpenMesh::PolyMesh_ArrayKernelT<>  OpenPolyMesh;
typedef OpenMesh::TriMesh_ArrayKernelT<>   TriMesh;

//using namespace std;
//using namespace Eigen;
using std::vector;
using std::string;
using Eigen::VectorXd;
using Eigen::MatrixXi;
using Eigen::Matrix3Xd;
using Eigen::MatrixXd;
using std::cout;
using std::endl;

///////////////////////////////////////////////////////////////
// Name Declaration
///////////////////////////////////////////////////////////////

#define CASE_FAB_READY    0
#define CASE_PENETRATION  1
#define CASE_GAP          2

#define DIR_UNDEFINED     0
#define DIR_NEG           1
#define DIR_POS           2

#define FREE_ANGLE   0
#define ERROR_ANGLE -1

#define SHOW_WHITE_FACE 0
#define SHOW_POLYGON_CLUSTER_COLOR 1
#define SHOW_BLOCK_CLUSTER_COLOR 2

///////////////////////////////////////////////////////////////
// Function Declaration
///////////////////////////////////////////////////////////////

// Color interpolation
void RedColorInterpolation(VectorXd planarityList, MatrixXd & colorMap);

// Debug
void PrintVerList(vector<Vector3d> & verList, string str);
void PrintMatrix(const Eigen::SparseMatrix<double>& _sparse_matrix);
void IsVeclocitySame(const VelocityData& _solution, const Eigen::MatrixXd& _part_graph_input);// only consider translation
void FindFixedParts(const VelocityData& _solution, std::vector<int>& _fixed_parts);

// String Operations
void GetFolderPath(string filePath, string& folderPath);
void GetFolderPath_Win(string filePath, string &folderPath);
void GetFolderPath(const char filePath[], char folderPath[]);
string GetFileType(const char filePath[]);
void GetFileName(string filePath, string& fileName);
void GetFileName_Win(string filePath, string & fileName);


// Intersections
bool IsPolygonIntersection(const _Polygon<double> & _poly1, const _Polygon<double>& _poly2);
bool Line2DIntersection(const Eigen::Vector2d & _point1, const Eigen::Vector2d & _direction1, 
    const Eigen::Vector2d & _point2, const Eigen::Vector2d & _direction2, 
    double& _t1, double& _t2, double _epsilon = 1e-5);
bool RaySegmentIntersection(const Eigen::Vector2d & _ray_point, const Eigen::Vector2d & _ray_direction, 
    const Eigen::Vector2d & _segment_point1, const Eigen::Vector2d & _segment_point2, double& _t_ray, double _epsilon = 1e-5);
bool RaySegmentIntersection(const Eigen::Vector3d& ray_point,
    const Eigen::Vector3d& ray_dir,
    const Eigen::Vector3d& seg_p1,
    const Eigen::Vector3d& seg_p2,
    double& t_ray,
    double eps = 1e-5);
bool PlanePolylineIntersection(const Vector3d& _plane_normal, const Vector3d& _plane_center, const vector<Vector3d>& _polyline, vector<Vector3d>& _intersections);
std::optional<std::pair<Eigen::Vector3d, Eigen::Vector3d>> IntersectPlanes(
    const Eigen::Vector3d& normal0, const Eigen::Vector3d& center0,
    const Eigen::Vector3d& normal1, const Eigen::Vector3d& center1);

// Mesh Volume and Polygon matching
Vector3d ComputePolygonCenter(vector<Vector3d> & verList);
void MoveToCenter(MatrixXd & verMat);
//void MoveToCenter_ShapeOp(ShapeOp::Matrix3X & verMat);
//void MoveToSameCenter_ShapeOp(ShapeOp::Matrix3X & referP, ShapeOp::Matrix3X & currP);
bool IsVerListEqual(vector<Vector3d> & verList_1, vector<Vector3d> & verList_2);
int ComputeMatchingNum(vector<int> v1, vector<int> v2);
int IsCurrListInExistingList(vector< vector<int> > existingList, vector<int> currList);
double ComputeAverageLength(const vector<Vector3d> & verList);
vector<Vector3d> CombineTwoVector(const vector<Vector3d> & upperList, const vector<Vector3d> & lowerList);
void SplitTwoVector(const vector<Vector3d> & combinedVector, vector<Vector3d> & upperList, vector<Vector3d> & lowerList);
Vector3d PolyMeshPoint2EigenVector3d(const OpenPolyMesh::Point & p1);
vector<Vector3d> PolyMeshPointList2EigenVector3dList(const vector<OpenPolyMesh::Point> & p1_list);
OpenPolyMesh::Point EigenVector3d2PolyMeshPoint(const Vector3d & p1);
void Matrix2VectorList(const MatrixXd & V, vector<Vector3d> & verList);
bool IsTwoBlockMatrixEqual(const MatrixXd & V_1, const MatrixXd & V_2);
vector<Vector3d> ComputeMiddlePlane(const vector<Vector3d> & verList_1, const vector<Vector3d> & verList_2);
vector<Vector3d> CombineTwoBlockVerLists(const vector<Vector3d> & verList_1, const vector<Vector3d> & verList_2);
vector<Vector3d> CombineTwoBlockVerLists_clockwise(const vector<Vector3d> & verList_1, const vector<Vector3d> & verList_2);
Vector3d ComputePolygonCentroid(const vector<Vector3d> & verList);
Vector3d ComputePolygonCentroid(const MatrixXd & p);
Vector3d ComputeMatrixCentroid(const MatrixXd & p);
void ComputePointsBoundingBox(const MatrixXd& _points, Vector3d& _min, Vector3d& _max);
void ComputeMeshesBoundingBox(const vector<shared_ptr<PolyMesh<double>>>& _meshes, Box<double>& _bounding_box);
void MoveToCenter(vector<shared_ptr<PolyMesh<double>>>& _meshes);
void ScaleMesh(vector<shared_ptr<PolyMesh<double>>>& _meshes, double _size);// scale, such that the max size of the bounding box is input size
double AngleBetweenVectors(const Eigen::Vector3d& a, const Eigen::Vector3d& b);
double ClockwiseAngleBetweenVectors(const Eigen::Vector3d& _from, const Eigen::Vector3d& _to, const Eigen::Vector3d& _normal);
double SignedAngleBetweenVectors(const Eigen::Vector2d & _from, const Eigen::Vector2d & _to);
double CrossProduct(const Eigen::Vector2d & _a, const Eigen::Vector2d & _b);

// Mesh Volume Calculation
double ComputeSignedVolumeOfTriangle(const Vector3d & p1, const Vector3d & p2, const Vector3d & p3);
double ComputeVolumeOfMesh(const MatrixXd & V_intersection, const MatrixXi & F_intersection);

// The scalar function for which the gradient is needed
double TriangleArea2D(const Eigen::Vector2d& _v1, const Eigen::Vector2d& _v2, const Eigen::Vector2d& _v3);
double TriangleAreaNGradient2D(const Eigen::Vector2d& _v1, const Eigen::Vector2d& _v2, const Eigen::Vector2d& _v3, 
    Eigen::Vector2d& _gradient_v1, Eigen::Vector2d& _gradient_v2, Eigen::Vector2d& _gradient_v3);
autodiff::var TriangleArea2D(const autodiff::ArrayXvar& _x);
double Variance(const vector<double>& _x, Eigen::VectorXd& _gradient);
double SquaredDistancePointToLineSegment(const Eigen::Vector2d& _point, const Eigen::Vector2d& _line_point0, const Eigen::Vector2d& _line_point1,
	Eigen::Vector2d& _gradient_point, Eigen::Vector2d& _gradient_line_point0, Eigen::Vector2d& _gradient_line_point1);
double DistancePointToLineSegment(const Eigen::Vector2d& _point, const Eigen::Vector2d& _line_point0, const Eigen::Vector2d& _line_point1);
double DistancePointToLineSegment(const Eigen::Vector3d& _point, const Eigen::Vector3d& _line_point0, const Eigen::Vector3d& _line_point1);

// Utility Solver
double SolveEqua(double a, double b, double c);
double SolveEqua2(double a, double b, double c);
double SolvePointToCircleK1(double Pointx, double Pointy, double Cx, double Cy, double r);
double SolvePointToCircleK2(double Pointx, double Pointy, double Cx, double Cy, double r);
void UpIntersectionOfCircles(double ans[2], double O1_x, double O1_y, double O1_R, double O2_x, double O2_y, double O2_R);
void DownIntersectionOfCircles(double ans[2], double O1_x, double O1_y, double O1_R, double O2_x, double O2_y, double O2_R);
bool isIntersectOfCircles(double O1_x, double O1_y, double O1_R, double O2_x, double O2_y, double O2_R);

// Discregrid mesh data
// input polymesh should be triangular mesh
void PolyMesh2DiscregridMesh_Triangle(shared_ptr<PolyMesh<double>> polyMesh,
    std::vector<Eigen::Vector3d>& vertices, std::vector<std::array<unsigned int, 3>>& faces);

// OpenPolyMesh data to libigl rendering data
void Matrix2PolyMesh(OpenPolyMesh & polyMesh, MatrixXd V, MatrixXi F);
void PolyMesh2Matrix(OpenPolyMesh polyMesh, MatrixXd & V, MatrixXi & F);
void PolyMesh2Edge(OpenPolyMesh polyMesh, MatrixXd & p1_mat, MatrixXd & p2_mat);
void PolyMesh2Planarity(OpenPolyMesh polyMesh, VectorXd & planarityList);
void PolyMesh2ClusteringLabel(OpenPolyMesh polyMesh, VectorXd & labelList);
void PolyMesh2BlockClusterLabel(OpenPolyMesh polyMesh, VectorXd & labelList);
void PolyMesh2EdgeClusteringLabel(OpenPolyMesh polyMesh, VectorXd & labelList);
void PolyMesh2EdgeNormal(OpenPolyMesh polyMesh, MatrixXd & p1_mat, MatrixXd & p2_mat);
void PolyMesh2FabTestLabel(OpenPolyMesh polyMesh, MatrixXd & p1_mat, MatrixXd & p2_mat, VectorXd & fabLabelList);

// CGAL SurfaceMesh data transfer
void Eigen2CgalMesh(const Eigen::MatrixXd& V, const Eigen::MatrixXi& F, SurfaceMesh& _mesh);
void CgalMesh2Eigen(const SurfaceMesh& _mesh, Eigen::MatrixXd& V, Eigen::MatrixXi& F);
void OpenMesh2CgalMesh(const OpenPolyMesh& open_mesh, SurfaceMesh& cgal_mesh);
void CgalMesh2OpenMesh(const SurfaceMesh& cgal_mesh, OpenPolyMesh& open_mesh);

// OpenPolyMesh data and ShapeOp matrix data transfer
void PolyMesh2ShapeOpMatrix(OpenPolyMesh polyMesh, Matrix3Xd & verMat, vector< vector<int> > & faceVerList);
void PolyMesh2ShapeOpMatrix(OpenPolyMesh polyMesh, Matrix3Xd & verMat,
                            vector< vector<int> > & faceVerList, vector< vector<int> > & edgeVerList,
                            vector<double> & targetLengthList, vector< vector<int> > & angleVerList,
                            vector<double> & targetScaleList);
void PolyMesh2ShapeOpMatrix(OpenPolyMesh polyMesh, Matrix3Xd & verMat,
                            vector< vector<int> > & faceVerList,
                            vector< vector<int> > & edgeVerList,vector<double> & targetLengthList,
                            vector< vector<int> > & angleVerList, vector<double> & targetScaleList,
                            vector< vector<int> > & diagonalVerList, vector<double> & targetDiagonalList);
void PolyMesh2ShapeOpMatrix(OpenPolyMesh polyMesh, Matrix3Xd & verMat,
                            vector< vector<int> > & faceVerList,
                            vector< vector<int> > & edgeVerList,vector<double> & targetLengthList,
                            vector< vector<int> > & angleVerList, vector<double> & targetScaleList,
                            vector< vector<int> > & diagonalVerList, vector<double> & targetDiagonalList,
                            int & worstFabVer, vector< vector<int> > & worstPolygonEdgeList, vector< vector<int> > & worstDiagonal,
                            vector<int> & worstPlanarityVerList, vector< vector<int> > & worstDihedralAngleVerList);
void ShapeOpMatrix2PolyMesh(OpenPolyMesh & polyMesh, Matrix3Xd verMat, vector< vector<int> > faceVerList);
void ShapeOpMatrix2VerList(Matrix3Xd verMat, vector<Vector3d> & verList);
void ShapeOpMatrix2OriPolyMesh(OpenPolyMesh & polyMesh, Matrix3Xd verMat);

// OpenPolyMesh property transfer
OpenPolyMesh::HalfedgeHandle FindHalfedge(const OpenPolyMesh & m, OpenPolyMesh::VertexHandle v1, OpenPolyMesh::VertexHandle v2);
OpenPolyMesh::EdgeHandle FindEdge(const OpenPolyMesh& m, OpenPolyMesh::VertexHandle v1, OpenPolyMesh::VertexHandle v2);
void NormalListPropertyTransfer(OpenPolyMesh * polyMesh, OpenPolyMesh * triMesh);
void EdgeNormalPropertyTransfer(OpenPolyMesh * polyMesh, OpenPolyMesh * triMesh);
void PlanarityPropertyTransfer(OpenPolyMesh * polyMesh, OpenPolyMesh * triMesh);
void ClusteringLabelPropertyTransfer(OpenPolyMesh * polyMesh, OpenPolyMesh * triMesh);
void BlockClusteringLabelPropertyTransfer(OpenPolyMesh * polyMesh, OpenPolyMesh * triMesh);

// PolyMesh convert to OpenPolyMesh
void ConvertPolyMeshToOpenMesh(const PolyMesh<double>& poly_mesh, OpenPolyMesh& open_mesh);
void ConvertOpenMeshToPolyMesh(OpenPolyMesh open_mesh, PolyMesh<double>& poly_mesh);

// OpenPolyMesh Get Operation
void GetFaceVerList(OpenPolyMesh * polyMesh, OpenPolyMesh::FaceIter fh, vector<Vector3d> & verList);

// Least Squares Method
void FindFittedPlane_LSM(MatrixXd points, Vector3d & normal, double & d);
void FindFittedPlane_LSM(vector<Vector3d> verList, Vector3d & normal);

// Add Property to OpenPolyMesh
void AddVertexTextureCoord2PolyMesh(OpenPolyMesh & triMesh);

// Random Stuff
vector<int> GetRandomObjIndexList(vector<float> possibList, float alpha, int objNum);
int GetRandomObjIndex(vector<float> possibList, float alpha);
vector<float> PossibExpMapping(vector<float> possibList, float alpha);
float GetRandomNumber(int seedIndex);



#endif //HELPFUNC_H


