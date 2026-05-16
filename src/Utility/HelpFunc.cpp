///////////////////////////////////////////////////////
//HelpFunc.cpp
//
// Additional Functions
//
//
////////////////////////////////////////////////////////

#include "HelpFunc.h"
#include <Eigen/Geometry>
#include <iostream>
#include <iomanip>
using std::cout;
using std::endl;
using std::setw;
using std::left;
using Eigen::RowVector3d;
using std::vector;

// Color scheme table
Vector3d colorTable[16] = {
        Vector3d(0.6, 0.6, 0.9),   //  1: Orange
        Vector3d(0.9, 0.6, 0.4),   //  2: Light Blue
        Vector3d(0.7, 0.3, 0.9),   //  3: Green
        Vector3d(0.4, 0.4, 0.9),   //  4: Blue
        Vector3d(0.8, 0.8, 0.8),   //  5: Light Gray

        Vector3d(0.9, 0.5, 0.5),   //  6: Red
        Vector3d(0.9, 0.9, 0.5),   //  7: Yellow
        Vector3d(0.4, 0.9, 0.4),   //  8: Purple
        Vector3d(0.4, 0.9, 0.9),   //  9: Cyan
        Vector3d(0.9, 0.3, 0.6),   // 10: Pink
        Vector3d(0.6, 0.4, 0.3),   // 11: Brown
        Vector3d(0.9, 0.6, 0.5),   // 12: LightSalmon

        Vector3d(0.5, 0.2, 0.5),   // 13: Dark Purple
        Vector3d(0.4, 0.8, 0.7),   // 14: Dark Cyan
        Vector3d(0.3, 0.4, 0.7),   // 15: Dark Blue
        Vector3d(0.6, 0.6, 0.3),   // 16: Dark Yellow
};




///======================================================================================//
///                                Color interpolation
///=====================================================================================//

void RedColorInterpolation(VectorXd planarityList, MatrixXd & colorMap)
{
    colorMap.resize(planarityList.size(), 3);

    for (int i = 0; i < planarityList.size(); ++i)
    {
        if (planarityList(i) <= 0.0005)
        {
            colorMap(i, 0) = 1;
            colorMap(i, 1) = 1;
            colorMap(i, 2) = 1;
        }
        else if (planarityList(i) >= 0.01)
        {
            colorMap(i, 1) = 0;
            colorMap(i, 2) = 0;
            colorMap(i, 0) = 0.9;
        }
        else
        {
            colorMap(i, 1) = 0;
            colorMap(i, 2) = 0;
            colorMap(i, 0) = 0.9 * (1.0 - ((planarityList(i) - 0.0005) / (0.01 - 0.0005)));
        }
    }
}




///======================================================================================//
///                                  Debug
///=====================================================================================//

void PrintVerList(vector<Vector3d> & verList, string str)
{
    cout << "----------------------------------" << endl;
    cout << str << endl;
    for (int i = 0; i < verList.size(); ++i)
    {
        cout << verList[i][0] << " " << verList[i][1] << " " << verList[i][2] << endl;
    }
    cout << "----------------------------------" << endl << endl;
}


void PrintMatrix(const Eigen::SparseMatrix<double>& _sparse_matrix)
{
    Eigen::SparseMatrix<double> sparse_matrix = _sparse_matrix;
    for (int iRow = 0; iRow < sparse_matrix.rows(); ++iRow)
    {
        for (int iCol = 0; iCol < sparse_matrix.cols(); ++iCol)
        {
            cout << setw(10) << left << sparse_matrix.coeffRef(iRow, iCol) << "   ";
        }
        cout << endl;
    }
}

void IsVeclocitySame(const VelocityData& _solution, const Eigen::MatrixXd& _part_graph_input)
{
    if (_solution.traslation.size() != _part_graph_input.rows())
    {
		cout << "IsVeclocitySame(): size not match" << endl;
		return;
	}

    // compute relative velocity to part0
    std::vector<Vector3d> solution_relative_velocity(_solution.traslation.size());
    for (int i = 0; i < _solution.traslation.size(); ++i)
    {
		solution_relative_velocity[i] = _solution.traslation[i] - _solution.traslation[0];
	}
    std::vector<Vector3d> part_graph_input_relative_velocity(_part_graph_input.rows());
    for (int i = 0; i < _part_graph_input.rows(); ++i)
    {
        part_graph_input_relative_velocity[i] = 
            Vector3d(_part_graph_input(i, 0), _part_graph_input(i, 1), _part_graph_input(i, 2)) - 
            Vector3d(_part_graph_input(0, 0), _part_graph_input(0, 1), _part_graph_input(0, 2));
    }

    //check
    int same_count = 0;
    int parallel_count = 0;
    for (int i = 0; i < _solution.traslation.size(); ++i)
    {
        if ((solution_relative_velocity[i] - part_graph_input_relative_velocity[i]).norm() < 1e-5)
        {
            same_count++;
            parallel_count++;
		}       
        else if (solution_relative_velocity[i].cross(part_graph_input_relative_velocity[i]).norm() < 1e-5)// check parallel
        {
            if (solution_relative_velocity[i].dot(part_graph_input_relative_velocity[i]) > 0)
            {
                parallel_count++;
            }
        }
        else
        {
            cout << "IsVeclocitySame(): not same nor parallel" << endl;
            return;
        }   
	}

    if (same_count == _solution.traslation.size())
    {
		cout << "IsVeclocitySame(): same" << endl;
	}
    else if (parallel_count == _solution.traslation.size())
    {
		cout << "IsVeclocitySame(): parallel" << endl;
	}
    else
    {
		cout << "ERROR IsVeclocitySame():  should not have such case" << endl;
	}
}

void FindFixedParts(const VelocityData& _solution, std::vector<int>& _fixed_parts)
{
    for (int i = 0; i < _solution.traslation.size(); ++i)
    {
        if (_solution.traslation[i].norm() < 1e-5 && _solution.rotation[i].norm() < 1e-5)
        {
			_fixed_parts.push_back(i);
		}
	}
}


///======================================================================================//
///                                 String Operations
///======================================================================================//

void GetFolderPath(string filePath, string &folderPath)
{
    // Subtract Puz file folder path
    size_t foundFolder = filePath.find_last_of('/'); // Note: this applies for Mac only
    folderPath = filePath.substr(0, foundFolder + 1);
}

void GetFolderPath_Win(string filePath, string& folderPath)
{
    // Subtract Puz file folder path
    size_t foundFolder = filePath.find_last_of('\\');
    folderPath = filePath.substr(0, foundFolder + 1);
}

void GetFolderPath(const char filePath[], char folderPath[])
{
    string sFilePath = string(filePath);

    // Subtract Puz file folder path
    size_t foundFolder = sFilePath.find_last_of('\\');
    string sFolderPath = sFilePath.substr(0, foundFolder + 1);
    sprintf(folderPath, "%s", sFolderPath.c_str());

}

string GetFileType(const char filePath[])
{
    string sFilePath = string(filePath);

    // Subtract file extension type
    size_t stringLen = sFilePath.size();
    size_t foundType = sFilePath.find_last_of('.');
    string sFileType = sFilePath.substr(foundType + 1, stringLen - (foundType + 1));

    return sFileType;
}

void GetFileName(string filePath, string & fileName)
{
    // Subtract Puz file folder path
    size_t foundFolder = filePath.find_last_of('/'); // Note: this applies for Mac only

    fileName = filePath.substr(foundFolder + 1, filePath.size() - 1);
}

void GetFileName_Win(string filePath, string& fileName)
{
    // Subtract Puz file folder path
    size_t foundFolder = filePath.find_last_of('\\'); // Note: this applies for Win only

    fileName = filePath.substr(foundFolder + 1, filePath.size() - 1);
}



///======================================================================================//
///                                    Mesh Volume
///======================================================================================//

bool IsPolygonIntersection(const _Polygon<double>& _poly1, const _Polygon<double>& _poly2)
{
    if (_poly1.vers.size() == 0 || _poly2.vers.size() == 0)
    {
        return false;
    }

    // check whether two faces are on the same plane
    Vector3d normal1 = _poly1.normal();
    Vector3d normal2 = _poly2.normal();
    if (abs(normal1.cross(normal2).norm()) > 1e-5)
    {
        // normal vectors are not parallel
        return false;
    }
    else if (abs(normal1.dot(_poly1.vers[0]->pos - _poly2.vers[0]->pos)) > 1e-5)// futher check whether on the same plane
    {
        return false;
    }
    // on the same plane, we check intersection
    PolyPolyBoolean<double> ppIntersec;
    vector<Vector3d> polyI = _poly1.getVertices();
    vector<Vector3d> polyJ = _poly2.getVertices();
    vector<vector<Vector3d>> contactPtLists;
    ppIntersec.computePolygonsIntersection(polyI, polyJ, contactPtLists);
    if (contactPtLists.size() > 0)
    {
        return true;
    }

    return false;
}

bool Line2DIntersection(const Eigen::Vector2d& _point1, const Eigen::Vector2d& _direction1, 
    const Eigen::Vector2d& _point2, const Eigen::Vector2d& _direction2, 
    double& _t1, double& _t2, double _epsilon)
{
    // line1: p1 + t1 * d1
    // line2: p2 + t2 * d2
    // solve line1 = line2 for t1 and t2
    // return false lines are parallel

    double det = -_direction1[0] * _direction2[1] + _direction1[1] * _direction2[0];
    if (abs(det) < _epsilon)
    {
		return false;
	}
    Eigen::Vector2d point21 = _point2 - _point1;

    _t1 = (-_direction2[1] * point21[0] + _direction2[0] * point21[1]) / det;
    _t2 = (_direction1[0] * point21[1] - _direction1[1] * point21[0]) / det;

	return true;
}

bool RaySegmentIntersection(const Eigen::Vector2d& _ray_point, const Eigen::Vector2d& _ray_direction, 
    const Eigen::Vector2d& _segment_point1, const Eigen::Vector2d& _segment_point2, double& _t_ray, double _epsilon)
{
    // ray: p + t * d
	// segment: p1 + t1 * (p2 - p1)
	// solve ray = segment for t and t1
	// return false if no intersection

	Eigen::Vector2d segment_direction = _segment_point2 - _segment_point1;
	double t1, t2;
    if (!Line2DIntersection(_ray_point, _ray_direction, _segment_point1, segment_direction, t1, t2, _epsilon))
    {
        //cout << "RaySegmentIntersection(): lines are parallel" << endl;
		return false;
	}
    else if (t1 < -_epsilon || t2 < -_epsilon || t2 > 1.0 + _epsilon)
    {
        //cout << "RaySegmentIntersection(): no intersection" << endl;
        //cout << "t1: " << t1 << " t2: " << t2 << endl;
		return false;
	}
    else
    {
		_t_ray = t1;
		return true;
	}

	return false;// should not reach here
}

bool RaySegmentIntersection(const Eigen::Vector3d& ray_point,
    const Eigen::Vector3d& ray_dir,
    const Eigen::Vector3d& seg_p1,
    const Eigen::Vector3d& seg_p2,
    double& t_ray,
    double eps)
{
    Eigen::Vector3d seg_dir = seg_p2 - seg_p1;
    Eigen::Vector3d diff = seg_p1 - ray_point;

    // Check coplanarity
    double coplanar = diff.dot(ray_dir.cross(seg_dir));
    if (std::abs(coplanar) > eps) {
        return false; // skew lines, no intersection
    }

    // Build 2D system: project onto largest component plane
    int maxc;
    ray_dir.cwiseAbs().maxCoeff(&maxc); // choose axis with largest direction component
    int i1 = (maxc + 1) % 3;
    int i2 = (maxc + 2) % 3;

    Eigen::Matrix2d A;
    A << ray_dir[i1], -seg_dir[i1],
        ray_dir[i2], -seg_dir[i2];
    Eigen::Vector2d b(diff[i1], diff[i2]);

    if (std::abs(A.determinant()) < eps) return false; // directions nearly parallel in projection

    Eigen::Vector2d sol = A.fullPivLu().solve(b);
    double t = sol[0];
    double u = sol[1];

    if (t < -eps) return false;       // behind ray
    if (u < -eps || u > 1.0 + eps) return false; // outside segment

    t_ray = t;
    return true;
}


bool PlanePolylineIntersection(const Vector3d& _plane_normal, const Vector3d& _plane_center, const vector<Vector3d>& _polyline, vector<Vector3d>& _intersections)
{
    _intersections.clear();
    if (_polyline.size() < 2)
    {
        return false;
    }
	// for each segment in the polyline
	// compute intersection with the plane
	// plane equation: (p - p0) . n = 0
	// segment equation: p = p1 + t * (p2 - p1), t in [0, 1]
	// => (p1 + t * (p2 - p1) - p0) . n = 0
	// => t = (n . (p0 - p1)) / (n . (p2 - p1))
	// if t in [0, 1], intersection point is p1 + t * (p2 - p1)
	// note: if the segment is parallel to the plane, we discard this case
    for (int i = 1; i < _polyline.size(); ++i)
    {
        Vector3d p1 = _polyline[i - 1];
        Vector3d p2 = _polyline[i];
        Vector3d seg_dir = p2 - p1;
        double denom = _plane_normal.dot(seg_dir);
        if (abs(denom) < 1e-8)
        {
            // segment is parallel to the plane
			//cout << "PlanePolylineIntersection(): segment is parallel to the plane, discard this case" << endl;
            continue;
        }
        double t = _plane_normal.dot(_plane_center - p1) / denom;
        if (t >= 0.0 && t <= 1.0)
        {
            Vector3d intersection = p1 + t * seg_dir;
            _intersections.push_back(intersection);
        }
    }
	return _intersections.size() > 0;
}

std::optional<std::pair<Eigen::Vector3d, Eigen::Vector3d>> IntersectPlanes(const Eigen::Vector3d& normal0, const Eigen::Vector3d& center0, const Eigen::Vector3d& normal1, const Eigen::Vector3d& center1)
{
    // Direction of intersection line
    Eigen::Vector3d dir = normal0.cross(normal1);

    // Check if planes are parallel (normals are colinear)
    if (dir.norm() < 1e-8) {
        //std::cerr << "Planes are parallel or coincident.\n";
        return std::nullopt;
    }

    // Solve for a point on the intersection line
    // We solve the system: normal0.dot(x - center0) = 0
    //                      normal1.dot(x - center1) = 0
    //                      dir.dot(x) = d (choose arbitrary d)

    Eigen::Matrix3d A;
    A.row(0) = normal0;
    A.row(1) = normal1;
    A.row(2) = dir;

    Eigen::Vector3d b;
    b(0) = normal0.dot(center0);
    b(1) = normal1.dot(center1);
    b(2) = 0; // arbitrary, since dir.dot(x) = 0 defines a plane

    // Solve using least squares
    Eigen::Vector3d point = A.colPivHouseholderQr().solve(b);

    return std::make_pair(point, dir.normalized());
}

Vector3d ComputePolygonCenter(vector<Vector3d> & verList)
{
    double xSum = 0;
    double ySum = 0;
    double zSum = 0;

    for (int i = 0; i < verList.size(); ++i)
    {
        xSum += verList[i][0];
        ySum += verList[i][1];
        zSum += verList[i][2];
    }

    Vector3d currCentroid;
    currCentroid(0) = xSum / double(verList.size() );
    currCentroid(1) = ySum / double(verList.size() );
    currCentroid(2) = zSum / double(verList.size() );

    return currCentroid;
}

void MoveToCenter(MatrixXd & verMat)
{
    // Move the model to the center (0, 0, 0)
    Vector3d minPoint = verMat.colwise().minCoeff();
    Vector3d maxPoint = verMat.colwise().maxCoeff();
    Vector3d currCenter = (maxPoint + minPoint) / 2;
    Vector3d offset = Vector3d(0,0,0) - currCenter;

    for (int i = 0; i < verMat.rows(); ++i)
    {
        verMat(i, 0) += offset(0);
        verMat(i, 1) += offset(1);
        verMat(i, 2) += offset(2);
    }
}

//void MoveToCenter_ShapeOp(ShapeOp::Matrix3X & verMat)
//{
//    // Move the model to the center (0, 0, 0)
//    Vector3d minPoint = verMat.rowwise().minCoeff();
//    Vector3d maxPoint = verMat.rowwise().maxCoeff();
//    Vector3d currCenter = (maxPoint + minPoint) / 2;
//    Vector3d offset = Vector3d(0,0,0) - currCenter;
//
//    for (int i = 0; i < verMat.cols(); ++i)
//    {
//        verMat(0, i) += offset(0);
//        verMat(1, i) += offset(1);
//        verMat(2, i) += offset(2);
//    }
//}

//void MoveToSameCenter_ShapeOp(ShapeOp::Matrix3X & referP, ShapeOp::Matrix3X & currP)
//{
//    // Compute referCenter
//    Vector3d minPoint_refer = referP.rowwise().minCoeff();
//    Vector3d maxPoint_refer = referP.rowwise().maxCoeff();
//    Vector3d referCenter = (minPoint_refer + maxPoint_refer) / 2.0f;
//
//    // Compute currCenter
//    Vector3d minPoint_curr = currP.rowwise().minCoeff();
//    Vector3d maxPoint_curr = currP.rowwise().maxCoeff();
//    Vector3d currCenter = (minPoint_curr + maxPoint_curr) / 2.0f;
//
//    // Move the currP to the referCenter
//    Vector3d offset = referCenter - currCenter;
//
//    for (int i = 0; i < currP.cols(); ++i)
//    {
//        currP(0, i) += offset(0);
//        currP(1, i) += offset(1);
//        currP(2, i) += offset(2);
//    }
//}

bool IsVerListEqual(vector<Vector3d> & verList_1, vector<Vector3d> & verList_2)
{
    for (int i = 0; i < verList_1.size(); ++i)
    {
        if (find(verList_2.begin(), verList_2.end(), verList_1[i]) == verList_2.end())
            return false;
    }

    return true;
}

int ComputeMatchingNum(vector<int> v1, vector<int> v2)
{
    /// v1, v2 should be share the same size
    if (v1.size() != v2.size())
        return 0;

    int count = 0;

    for (int i = 0; i < v1.size(); ++i)
    {
        if (v1[i] == v2[i])
            count++;
    }

    return count;
}

int IsCurrListInExistingList(vector< vector<int> > existingList, vector<int> currList)
{
    for (int i = 0; i < currList.size(); ++i)
    {
        if (std::find(existingList.begin(), existingList.end(), currList) != existingList.end())
            return (std::find(existingList.begin(), existingList.end(), currList) - existingList.begin());

        currList.push_back(currList[0]);
        currList.erase(currList.begin());
    }

    return -1;
}

double ComputeAverageLength(const vector<Vector3d> & verList)
{
    double totalLength = 0;

    for (int i = 1; i < verList.size(); ++i)
    {
        totalLength += (verList[i] - verList[i - 1]).norm();
    }
    totalLength += (verList[0] - verList[verList.size() - 1]).norm();

    return totalLength / double(verList.size());
}

vector<Vector3d> CombineTwoVector(const vector<Vector3d> & upperList, const vector<Vector3d> & lowerList)
{
    vector<Vector3d> result;

    for (int i = 0; i < upperList.size(); ++i)
    {
        result.push_back(upperList[i]);
    }

    for (int j = 0; j < lowerList.size(); ++j)
    {
        result.push_back(lowerList[j]);
    }

    return result;
}

void SplitTwoVector(const vector<Vector3d> & combinedVector, vector<Vector3d> & upperList, vector<Vector3d> & lowerList)
{
    upperList.clear();
    lowerList.clear();

    int count = combinedVector.size();
    int half = count / 2;

    for (int i = 0; i < half; ++i)
    {
        upperList.push_back(combinedVector[i]);
        lowerList.push_back(combinedVector[i + half]);
    }
}

Vector3d PolyMeshPoint2EigenVector3d(const OpenPolyMesh::Point & p1)
{
    return Vector3d(p1[0], p1[1], p1[2]);
}

vector<Vector3d> PolyMeshPointList2EigenVector3dList(const vector<OpenPolyMesh::Point> & p1_list)
{
    vector<Vector3d> result;

    for (int i = 0; i < p1_list.size(); ++i)
    {
        result.push_back(Vector3d(p1_list[i][0], p1_list[i][1], p1_list[i][2]));
    }

    return result;
}

OpenPolyMesh::Point EigenVector3d2PolyMeshPoint(const Vector3d & p1)
{
    return OpenPolyMesh::Point(p1[0], p1[1], p1[2]);
}

void Matrix2VectorList(const MatrixXd & V, vector<Vector3d> & verList)
{
    for (int i = 0; i < V.rows(); ++i)
    {
        verList.push_back(Vector3d(V(i, 0), V(i, 1), V(i, 2)));
    }
}

bool IsTwoBlockMatrixEqual(const MatrixXd & V_1, const MatrixXd & V_2)
{
    if (V_1.rows() != V_2.rows())
        return false;

    vector<Vector3d> verList_1, verList_2;

    Matrix2VectorList(V_1, verList_1);
    Matrix2VectorList(V_2, verList_2);

    for (int i = 0; i < verList_2.size(); ++i)
    {
        if (std::find(verList_1.begin(), verList_1.end(), verList_2[i]) == verList_1.end())
            return false;
    }

    return true;
}

vector<Vector3d> ComputeMiddlePlane(const vector<Vector3d> & verList_1, const vector<Vector3d> & verList_2)
{
    vector<Vector3d> result;

    for (int i = 0; i < verList_1.size(); ++i)
    {
        result.push_back((verList_1[i] + verList_2[i]) / 2.0f);
    }

    return result;
}

vector<Vector3d> CombineTwoBlockVerLists(const vector<Vector3d> & verList_1, const vector<Vector3d> & verList_2)
{
    vector<Vector3d> result;

    for (int i = 0; i < verList_1.size(); ++i)
    {
        result.push_back(verList_1[i]);
        result.push_back(verList_2[i]);
    }

    return result;
}

vector<Vector3d> CombineTwoBlockVerLists_clockwise(const vector<Vector3d> & verList_1, const vector<Vector3d> & verList_2)
{
    vector<Vector3d> result;

    for (int i = 0; i < verList_1.size(); ++i)
    {
        result.push_back(verList_1[i]);
    }

    for (int i = verList_1.size() - 1; i >= 0; --i)
    {
        result.push_back(verList_2[i]);
    }

    return result;
}

Vector3d ComputePolygonCentroid(const vector<Vector3d> & verList)
{
    Vector3d result(0, 0, 0);

    for (int i = 0; i < verList.size(); ++i)
    {
        result += verList[i];
    }

    return (result / double(verList.size()));
}

Vector3d ComputePolygonCentroid(const MatrixXd & p)
{
    Vector3d result(0, 0, 0);

    for (int i = 0; i < p.cols(); ++i)
    {
        result += p.col(i);
    }

    return (result / double(p.cols()));
}

Vector3d ComputeMatrixCentroid(const MatrixXd & p)
{
    RowVector3d result(0.0, 0.0, 0.0);

    for (int i = 0; i < p.rows(); ++i)
    {
        result += p.row(i);
    }

    result = (result / double(p.rows()));

    return Vector3d(result[0], result[1], result[2]);
}

void ComputePointsBoundingBox(const MatrixXd& _points, Vector3d& _min, Vector3d& _max)
{
    _min = Vector3d(MAX_FLOAT, MAX_FLOAT, MAX_FLOAT);
    _max = Vector3d(MIN_FLOAT, MIN_FLOAT, MIN_FLOAT);
    for (int iPoint = 0; iPoint < _points.rows(); ++iPoint)
    {
        for (int j = 0; j < 3; ++j)
        {
            //cout << _points.row(iPoint)[j] << endl;
            if (_min[j] > _points.row(iPoint)[j])
            {
                _min[j] = _points.row(iPoint)[j];
            }
            if (_max[j] < _points.row(iPoint)[j])
            {
                _max[j] = _points.row(iPoint)[j];
            }
        }
    }
}

void ComputeMeshesBoundingBox(const vector<shared_ptr<PolyMesh<double>>>& _meshes, Box<double>& _bounding_box)
{
    double minX, minY, minZ, maxX, maxY, maxZ;
    minX = minY = minZ = MAX_FLOAT;
    maxX = maxY = maxZ = MIN_FLOAT;

    for (const auto& mesh : _meshes)
    {
        for (const auto& v : mesh->vertexList)
        {
            if (maxX < v->pos.x())  maxX = v->pos.x();
            if (minX > v->pos.x())  minX = v->pos.x();

            if (maxY < v->pos.y())  maxY = v->pos.y();
            if (minY > v->pos.y())  minY = v->pos.y();

            if (maxZ < v->pos.z())  maxZ = v->pos.z();
            if (minZ > v->pos.z())  minZ = v->pos.z();
        }
    }

    _bounding_box.minPt = Vector3d(minX, minY, minZ);
    _bounding_box.maxPt = Vector3d(maxX, maxY, maxZ);
    _bounding_box.cenPt = (_bounding_box.minPt + _bounding_box.maxPt) / 2;
    _bounding_box.size = _bounding_box.maxPt - _bounding_box.minPt;
}

void MoveToCenter(vector<shared_ptr<PolyMesh<double>>>& _meshes)
{
    Box<double> bounding_box;
    ComputeMeshesBoundingBox(_meshes, bounding_box);
    for (auto& mesh : _meshes)
    {
        mesh->translateMesh(-bounding_box.cenPt);
    }
}

void ScaleMesh(vector<shared_ptr<PolyMesh<double>>>& _meshes, double _size)
{
    Box<double> bounding_box;
	ComputeMeshesBoundingBox(_meshes, bounding_box);
    double max_size = bounding_box.size.maxCoeff();
    double scaling_factor = _size / max_size;
    Eigen::Vector3d scaling(scaling_factor, scaling_factor, scaling_factor);
	for (auto& mesh : _meshes)
	{
		mesh->scaleMesh(scaling);
	}
}

double AngleBetweenVectors(const Eigen::Vector3d & a, const Eigen::Vector3d & b)
{
    double angle = 0.0;

    angle = std::atan2(a.cross(b).norm(), a.dot(b));

    return angle;
}

double ClockwiseAngleBetweenVectors(const Eigen::Vector3d& _from, const Eigen::Vector3d& _to, const Eigen::Vector3d& _normal)
{
	double angle_by_dot = std::acos(_from.dot(_to) / (_from.norm() * _to.norm()));
	double final_angle = angle_by_dot;
    if (_from.cross(_to).dot(_normal) < 0)
    {
        final_angle = -final_angle;
    }
	return final_angle;
}

double SignedAngleBetweenVectors(const Eigen::Vector2d& _from, const Eigen::Vector2d& _to)
{
    //https://wumbo.net/formulas/angle-between-two-vectors-2d/
    double angle = std::atan2(_to(1) * _from(0) - _to(0) * _from(1), _from(0) * _to(0) + _from(1) * _to(1));

    return angle;
}

double CrossProduct(const Eigen::Vector2d& _a, const Eigen::Vector2d& _b)
{
    return _a(0) * _b(1) - _a(1) * _b(0);
}




///==============================================================================//
///                             Mesh Volume Calculation
///==============================================================================//

double ComputeSignedVolumeOfTriangle(const Vector3d & p1, const Vector3d & p2, const Vector3d & p3)
{
    double v321 = p3[0]*p2[1]*p1[2];
    double v231 = p2[0]*p3[1]*p1[2];
    double v312 = p3[0]*p1[1]*p2[2];
    double v132 = p1[0]*p3[1]*p2[2];
    double v213 = p2[0]*p1[1]*p3[2];
    double v123 = p1[0]*p2[1]*p3[2];
    return (1.0f/6.0f)*(-v321 + v231 + v312 - v132 - v213 + v123);
}

double ComputeVolumeOfMesh(const MatrixXd & V_intersection, const MatrixXi & F_intersection)
{
    double totalVolume = 0;

    for (int i = 0; i < F_intersection.rows(); ++i)
    {
        Vector3d p1(V_intersection(F_intersection(i, 0), 0), V_intersection(F_intersection(i, 0), 1), V_intersection(F_intersection(i, 0), 2));
        Vector3d p2(V_intersection(F_intersection(i, 1), 0), V_intersection(F_intersection(i, 1), 1), V_intersection(F_intersection(i, 1), 2));
        Vector3d p3(V_intersection(F_intersection(i, 2), 0), V_intersection(F_intersection(i, 2), 1), V_intersection(F_intersection(i, 2), 2));

        totalVolume += ComputeSignedVolumeOfTriangle(p1, p2, p3);
    }

    return fabs(totalVolume);
}

double TriangleArea2D(const Eigen::Vector2d& _v1, const Eigen::Vector2d& _v2, const Eigen::Vector2d& _v3)
{
    autodiff::ArrayXvar all_vertices(6);
    all_vertices << _v1[0], _v1[1], _v2[0], _v2[1], _v3[0], _v3[1];
    autodiff::var area = TriangleArea2D(all_vertices);
    return double(area);
}

double TriangleAreaNGradient2D(const Eigen::Vector2d& _v1, const Eigen::Vector2d& _v2, const Eigen::Vector2d& _v3,
    Eigen::Vector2d& _gradient_v1, Eigen::Vector2d& _gradient_v2, Eigen::Vector2d& _gradient_v3)
{
    autodiff::ArrayXvar all_vertices(6);
    all_vertices << _v1[0], _v1[1], _v2[0], _v2[1], _v3[0], _v3[1];
    autodiff::var area = TriangleArea2D(all_vertices);

    Eigen::VectorXd gradient = autodiff::gradient(area, all_vertices);
    _gradient_v1.x() = gradient[0];
    _gradient_v1.y() = gradient[1];
    _gradient_v2.x() = gradient[2];
    _gradient_v2.y() = gradient[3];
    _gradient_v3.x() = gradient[4];
    _gradient_v3.y() = gradient[5];

    return double(area);
}

autodiff::var TriangleArea2D(const autodiff::ArrayXvar& _x)
{
    // v1, v2, v3 are 3 vertices
    // x = [v1_x, v1_y, v2_x, v2_y, v3_x, v3_y]
    //return 0.5 * ((_v2 - _v1)[0] * (_v3 - _v1)[1] - (_v3 - _v1)[0] * (_v2 - _v1)[1]);
    return 0.5 * ((_x[2] - _x[0]) * (_x[5] - _x[1]) - (_x[4] - _x[0]) * (_x[3] - _x[1]));
}

double Variance(const vector<double>& _x, Eigen::VectorXd& _gradient)
{
    autodiff::ArrayXvar x(_x.size());
	for (int i = 0; i < _x.size(); ++i)
	{
		x[i] = _x[i];
	}

	autodiff::var average_x = x.sum() / double(_x.size());
	autodiff::var variance = 0;
	for (int i = 0; i < _x.size(); ++i)
	{
		variance += (x[i] - average_x) * (x[i] - average_x);
	}
	variance /= double(_x.size());
    
	_gradient = autodiff::gradient(variance, x);
	return double(variance);
}

double SquaredDistancePointToLineSegment(const Eigen::Vector2d& _point, const Eigen::Vector2d& _line_point0, const Eigen::Vector2d& _line_point1,
    Eigen::Vector2d& _gradient_point, Eigen::Vector2d& _gradient_line_point0, Eigen::Vector2d& _gradient_line_point1)
{
	//https://math.stackexchange.com/questions/175896/finding-a-point-along-a-line-a-certain-distance-away-from-another-point
	
    autodiff::ArrayXvar x(6);
	x << _point[0], _point[1], _line_point0[0], _line_point0[1], _line_point1[0], _line_point1[1];
    autodiff::Vector2var line_vector = x.segment(4, 2) - x.segment(2, 2);
	autodiff::Vector2var point_vector = x.segment(0, 2) - x.segment(2, 2);
	autodiff::var t = line_vector.dot(point_vector) / line_vector.squaredNorm();
	t = max(0.0, min(1.0, t));
    autodiff::Vector2var closest_point = autodiff::Vector2var(x.segment(2, 2)) + t * line_vector;
	autodiff::var squared_distance = (autodiff::Vector2var(x.segment(0, 2)) - closest_point).norm();

	autodiff::ArrayXvar gradient = autodiff::gradient(squared_distance, x);
	_gradient_point = Eigen::Vector2d(gradient[0], gradient[1]);
	_gradient_line_point0 = Eigen::Vector2d(gradient[2], gradient[3]);
	_gradient_line_point1 = Eigen::Vector2d(gradient[4], gradient[5]);

	return double(squared_distance);
}

double DistancePointToLineSegment(const Eigen::Vector2d& _point, const Eigen::Vector2d& _line_point0, const Eigen::Vector2d& _line_point1)
{
    Eigen::Vector2d v = _line_point1 - _line_point0;
    Eigen::Vector2d w = _point - _line_point0;

    double len2 = v.squaredNorm();
    if (len2 <= std::numeric_limits<double>::epsilon()) // degenerate segment
    {
        return (_point - _line_point0).norm();
    }

    double t = v.dot(w) / len2;
    t = std::clamp(t, 0.0, 1.0);

    Eigen::Vector2d projection = _line_point0 + t * v;
    return (_point - projection).norm();
}
double DistancePointToLineSegment(
    const Eigen::Vector3d& _point,
    const Eigen::Vector3d& _line_point0,
    const Eigen::Vector3d& _line_point1)
{
    Eigen::Vector3d v = _line_point1 - _line_point0;      // segment vector
    Eigen::Vector3d w = _point - _line_point0;            // vector from p0 to point

    double len2 = v.squaredNorm();                        // squared length of segment
    if (len2 == 0.0)                                      // degenerate segment (p0 == p1)
    {
        return (_point - _line_point0).norm();
    }

    // Projection parameter t of point onto infinite line (0 at p0, 1 at p1)
    double t = v.dot(w) / len2;
    t = std::clamp(t, 0.0, 1.0);                          // clamp to segment

    Eigen::Vector3d projection = _line_point0 + t * v;
    return (_point - projection).norm();
}


///==============================================================================//
///                              Utility solver
///==============================================================================//

double SolveEqua(double a, double b, double c)
{
    return (-b + sqrt(b*b - 4 * a*c)) / (2 * a);
}

double SolveEqua2(double a, double b, double c)
{
    return (-b - sqrt(b*b - 4 * a*c)) / (2 * a);
}

double SolvePointToCircleK1(double Pointx, double Pointy, double Cx, double Cy, double r)
{
    Cx -= Pointx;
    Cy -= Pointy;
    return SolveEqua(r*r - Cx*Cx, 2 * Cx*Cy, r*r - Cy*Cy);
}

double SolvePointToCircleK2(double Pointx, double Pointy, double Cx, double Cy, double r)
{
    Cx -= Pointx;
    Cy -= Pointy;
    return SolveEqua2(r*r - Cx*Cx, 2 * Cx*Cy, r*r - Cy*Cy);
}

void UpIntersectionOfCircles(double ans[2], double O1_x, double O1_y, double O1_R, double O2_x, double O2_y, double O2_R)
{
    double x1 = O1_x - O2_x;
    double y1 = O1_y - O2_y;
    double a = 4 * y1*y1 + 4 * x1*x1;
    double b = -4 * y1*(O2_R*O2_R - O1_R*O1_R + x1*x1 + y1*y1);
    double c = pow((O2_R*O2_R - O1_R*O1_R + x1*x1 + y1*y1), 2) - pow(2 * O2_R*x1, 2);
    //printf("%f   %f  %f\n", a, b, c);

    ans[1] = (-b + sqrt(b*b - 4 * a*c)) / (2.0 * a);
    ans[0] = (O2_R*O2_R - O1_R*O1_R + x1*x1 + y1*y1 - 2.0 * ans[1] * y1) / (2.0 * x1) + O2_x;
    ans[1] += +O2_y;
}

void DownIntersectionOfCircles(double ans[2], double O1_x, double O1_y, double O1_R, double O2_x, double O2_y, double O2_R)
{
    double x1 = O1_x - O2_x;
    double y1 = O1_y - O2_y;
    double a = 4 * y1*y1 + 4 * x1*x1;
    double b = -4 * y1*(O2_R*O2_R - O1_R*O1_R + x1*x1 + y1*y1);
    double c = pow((O2_R*O2_R - O1_R*O1_R + x1*x1 + y1*y1), 2) - pow(2 * O2_R*x1, 2);
    //printf("%f   %f  %f\n", a, b, c);

    ans[1] = (-b - sqrt(b*b - 4 * a*c)) / (2.0 * a);
    ans[0] = (O2_R*O2_R - O1_R*O1_R + x1*x1 + y1*y1 - 2.0 * ans[1] * y1) / (2.0 * x1) + O2_x;
    ans[1] += +O2_y;
}

bool isIntersectOfCircles(double O1_x, double O1_y, double O1_R, double O2_x, double O2_y, double O2_R)
{
    double x1 = O1_x - O2_x;
    double y1 = O1_y - O2_y;
    double a = 4 * y1*y1 + 4 * x1*x1;
    double b = -4 * y1*(O2_R*O2_R - O1_R*O1_R + x1*x1 + y1*y1);
    double c = pow((O2_R*O2_R - O1_R*O1_R + x1*x1 + y1*y1), 2) - pow(2 * O2_R*x1, 2);

    if (b*b - 4 * a*c < 0)    return false;
    else                      return true;
}

void PolyMesh2DiscregridMesh_Triangle(shared_ptr<PolyMesh<double>> polyMesh,
    std::vector<Eigen::Vector3d>& vertices, std::vector<std::array<unsigned int, 3>>& faces)
{
	vertices.clear();
	faces.clear();
	// Add vertices
	for (const auto& v : polyMesh->vertexList)
	{
		vertices.push_back(v->pos);
	}
	// Add faces
	for (const auto& f : polyMesh->polyList)
	{
		std::array<unsigned int, 3> face;
        face[0] = f->vers[0]->verID;
		face[1] = f->vers[1]->verID;
		face[2] = f->vers[2]->verID;
		faces.push_back(face);
	}


}




///==============================================================================//
///                         OpenPolyMesh data to libigl rendering data
///==============================================================================//

// Only for triangle mesh
void Matrix2PolyMesh(OpenPolyMesh & polyMesh, MatrixXd V, MatrixXi F)
{
    std::vector<OpenPolyMesh::VertexHandle>  face_vhandles;

    const int verNum = V.rows();
    std::vector<OpenPolyMesh::VertexHandle> vHandle(verNum);

    // Add vertices
    for (int i = 0; i < V.rows(); ++i)
    {
        vHandle[i] = polyMesh.add_vertex(OpenPolyMesh::Point(V(i, 0),V(i, 1),V(i, 2)));
    }

    // Add faces
    for (int i = 0; i < F.rows(); ++i)
    {
        face_vhandles.clear();
        for (int j = 0; j < 3; ++j)
        {
            face_vhandles.push_back(vHandle[F(i, j)]);
        }

        polyMesh.add_face(face_vhandles);
    }
}

template<typename Scalar>
void PolyMesh2Matrix(const PolyMesh<Scalar>& _polyMesh, MatrixXd& V, MatrixXi& F)
{

}

void PolyMesh2Matrix(OpenPolyMesh polyMesh, MatrixXd & V, MatrixXi & F)
{
    polyMesh.triangulate();

    V.resize(polyMesh.n_vertices(), 3);

    int i = 0;
    for (OpenPolyMesh::VertexIter v_it=polyMesh.vertices_begin(); v_it!=polyMesh.vertices_end(); ++v_it)
    {
        V(i, 0) = polyMesh.point(*v_it)[0];
        V(i, 1) = polyMesh.point(*v_it)[1];
        V(i, 2) = polyMesh.point(*v_it)[2];
        ++i;
    }

    F.resize(polyMesh.n_faces(), 3);

    i = 0;
    for (OpenPolyMesh::FaceIter f_it=polyMesh.faces_begin(); f_it!=polyMesh.faces_end(); ++f_it)
    {
        OpenPolyMesh::FaceVertexIter fv_it;

        int j = 0;
        for (fv_it=polyMesh.fv_iter( *f_it ); fv_it.is_valid(); ++fv_it)
        {
            F(i, j) = fv_it->idx();
            ++j;
        }
        ++i;
    }

//    cout << "done. " << endl;
}

void PolyMesh2Edge(OpenPolyMesh polyMesh, MatrixXd & p1_mat, MatrixXd & p2_mat)
{
    p1_mat.resize(polyMesh.n_edges(), 3);
    p2_mat.resize(polyMesh.n_edges(), 3);

    int i = 0;
    for (OpenPolyMesh::EdgeIter e_it=polyMesh.edges_begin(); e_it!=polyMesh.edges_end(); ++e_it)
    {
        const OpenPolyMesh::Point to   = polyMesh.point(polyMesh.to_vertex_handle(polyMesh.halfedge_handle(e_it,0)));
        const OpenPolyMesh::Point from = polyMesh.point(polyMesh.from_vertex_handle(polyMesh.halfedge_handle(e_it,0)));

        p1_mat(i, 0) = to[0];
        p1_mat(i, 1) = to[1];
        p1_mat(i, 2) = to[2];

        p2_mat(i, 0) = from[0];
        p2_mat(i, 1) = from[1];
        p2_mat(i, 2) = from[2];

        ++i;
    }
}

void PolyMesh2Planarity(OpenPolyMesh polyMesh, VectorXd & planarityList)
{
    planarityList.resize(polyMesh.n_faces());

    OpenMesh::FPropHandleT< double > currPlanarity;
    polyMesh.get_property_handle(currPlanarity, "facePlanarity");

    int i = 0;
    for (OpenPolyMesh::FaceIter f_it=polyMesh.faces_begin(); f_it!=polyMesh.faces_end(); ++f_it)
    {
//        cout << polyMesh.property( currPlanarity , *f_it ) << endl;
        planarityList(i) = polyMesh.property( currPlanarity , *f_it );
        ++i;
    }
}

void PolyMesh2ClusteringLabel(OpenPolyMesh polyMesh, VectorXd & labelList)
{
    labelList.resize(polyMesh.n_faces());

    OpenMesh::FPropHandleT< int > currLabel;
    polyMesh.get_property_handle(currLabel, "clusteringLabel");

    int i = 0;
    for (OpenPolyMesh::FaceIter f_it=polyMesh.faces_begin(); f_it!=polyMesh.faces_end(); ++f_it)
    {
        labelList(i) = polyMesh.property( currLabel , *f_it );
        ++i;
    }
}

void PolyMesh2BlockClusterLabel(OpenPolyMesh polyMesh, VectorXd & labelList)
{
    labelList.resize(polyMesh.n_faces());

    OpenMesh::FPropHandleT< int > currLabel;
    polyMesh.get_property_handle(currLabel, "blockClusteringLabel");

    int i = 0;
    for (OpenPolyMesh::FaceIter f_it=polyMesh.faces_begin(); f_it!=polyMesh.faces_end(); ++f_it)
    {
        labelList(i) = polyMesh.property( currLabel , *f_it );
//        cout << "GetCurrBlockLabel: " << polyMesh.property( currLabel , *f_it ) << endl;
        ++i;
    }
}

void PolyMesh2EdgeClusteringLabel(OpenPolyMesh polyMesh, VectorXd & labelList)
{
    labelList.resize(polyMesh.n_edges());

    OpenMesh::EPropHandleT< int > currLabel;
    polyMesh.get_property_handle(currLabel, "edgeClusteringLabel");

    int i = 0;
    for (OpenPolyMesh::EdgeIter e_it=polyMesh.edges_begin(); e_it!=polyMesh.edges_end(); ++e_it)
    {
//        cout << polyMesh.property( currLabel , *f_it ) << endl;
        labelList(i) = polyMesh.property( currLabel , *e_it );
        ++i;
    }
}

void PolyMesh2EdgeNormal(OpenPolyMesh polyMesh, MatrixXd & p1_mat, MatrixXd & p2_mat)
{
    p1_mat.resize(polyMesh.n_edges(), 3);
    p2_mat.resize(polyMesh.n_edges(), 3);

    int i = 0;
    for (OpenPolyMesh::EdgeIter e_it=polyMesh.edges_begin(); e_it!=polyMesh.edges_end(); ++e_it)
    {
        const OpenPolyMesh::Point to   = polyMesh.point(polyMesh.to_vertex_handle(polyMesh.halfedge_handle(e_it,0)));
        const OpenPolyMesh::Point from = polyMesh.point(polyMesh.from_vertex_handle(polyMesh.halfedge_handle(e_it,0)));

        auto center = (to + from) / 2;
        Vector3d centerVec(center[0], center[1], center[2]);

        OpenMesh::EPropHandleT< Vector3d > currNormal;
        polyMesh.get_property_handle(currNormal, "normal");

        p1_mat(i, 0) = centerVec[0];
        p1_mat(i, 1) = centerVec[1];
        p1_mat(i, 2) = centerVec[2];

        p2_mat(i, 0) = (centerVec[0] + polyMesh.property(currNormal, *e_it)[0] * 0.1);
        p2_mat(i, 1) = (centerVec[1] + polyMesh.property(currNormal, *e_it)[1] * 0.1);
        p2_mat(i, 2) = (centerVec[2] + polyMesh.property(currNormal, *e_it)[2] * 0.1);

//        cout << "to: " << p1_mat(i, 0) << p1_mat(i, 1) << p1_mat(i, 2) << endl;
//        cout << "from: " << p2_mat(i, 0) << p2_mat(i, 1) << p2_mat(i, 2) << endl;

        ++i;
    }
}

void PolyMesh2FabTestLabel(OpenPolyMesh polyMesh, MatrixXd & p1_mat, MatrixXd & p2_mat, VectorXd & fabLabelList)
{
    // Get problemVerPair to mesh
    OpenMesh::MPropHandleT< vector<std::tuple<Vector3d, Vector3d, int>> > problemVerPair;
    polyMesh.get_property_handle(problemVerPair, "problemVerPair");

    fabLabelList.resize(polyMesh.property(problemVerPair).size());
    p1_mat.resize(polyMesh.property(problemVerPair).size(), 3);
    p2_mat.resize(polyMesh.property(problemVerPair).size(), 3);

    for (int i = 0; i < polyMesh.property(problemVerPair).size(); ++i)
    {
        auto p1 = std::get<0>(polyMesh.property(problemVerPair)[i]);
        auto p2 = std::get<1>(polyMesh.property(problemVerPair)[i]);
        auto currLabel = std::get<2>(polyMesh.property(problemVerPair)[i]);

        p1_mat(i, 0) = p1[0];
        p1_mat(i, 1) = p1[1];
        p1_mat(i, 2) = p1[2];

        p2_mat(i, 0) = p2[0];
        p2_mat(i, 1) = p2[1];
        p2_mat(i, 2) = p2[2];

        fabLabelList(i) = currLabel;
    }
}

void Eigen2CgalMesh(const Eigen::MatrixXd& V, const Eigen::MatrixXi& F, SurfaceMesh& _mesh)
{
    SurfaceMesh& mesh = _mesh;
    std::vector<SurfaceMesh::Vertex_index> vertex_map;

    for (int i = 0; i < V.rows(); ++i) {
        vertex_map.push_back(mesh.add_vertex(Kernel::Point_3(V(i, 0), V(i, 1), V(i, 2))));
    }

    for (int i = 0; i < F.rows(); ++i) {
        mesh.add_face(vertex_map[F(i, 0)], vertex_map[F(i, 1)], vertex_map[F(i, 2)]);
    }
}

void CgalMesh2Eigen(const SurfaceMesh& _mesh, Eigen::MatrixXd& V_out, Eigen::MatrixXi& F_out)
{
	const SurfaceMesh& mesh = _mesh;
    std::map<SurfaceMesh::Vertex_index, int> vmap;
    V_out.resize(mesh.number_of_vertices(), 3);
    int vi = 0;
    for (auto v : mesh.vertices()) {
        const auto& p = mesh.point(v);
        V_out.row(vi) << p.x(), p.y(), p.z();
        vmap[v] = vi++;
    }

    F_out.resize(mesh.number_of_faces(), 3);
    int fi = 0;
    for (auto f : mesh.faces()) {
        int j = 0;
        for (auto v : CGAL::vertices_around_face(mesh.halfedge(f), mesh)) {
            F_out(fi, j++) = vmap[v];
        }
        fi++;
    }
}

void OpenMesh2CgalMesh(const OpenPolyMesh& open_mesh, SurfaceMesh& cgal_mesh)
{
    std::map<OpenPolyMesh::VertexHandle, SurfaceMesh::Vertex_index> vmap;
    for (auto v : open_mesh.vertices()) {
        const auto& p = open_mesh.point(v);
        SurfaceMesh::Vertex_index cv = cgal_mesh.add_vertex(Kernel::Point_3(p[0], p[1], p[2]));
        vmap[v] = cv;
    }
    for (auto f : open_mesh.faces()) {
        std::vector<SurfaceMesh::Vertex_index> face_vertices;
        for (auto fv : open_mesh.fv_range(f)) {
            face_vertices.push_back(vmap[fv]);
        }
        cgal_mesh.add_face(face_vertices);
	}
}

void CgalMesh2OpenMesh(const SurfaceMesh& cgal_mesh, OpenPolyMesh& open_mesh)
{
    std::map<SurfaceMesh::Vertex_index, OpenPolyMesh::VertexHandle> vmap;
    for (auto v : cgal_mesh.vertices()) {
        const auto& p = cgal_mesh.point(v);
        OpenPolyMesh::VertexHandle ov = open_mesh.add_vertex(OpenPolyMesh::Point(p.x(), p.y(), p.z()));
        vmap[v] = ov;
    }
    for (auto f : cgal_mesh.faces()) {
        std::vector<OpenPolyMesh::VertexHandle> face_vertices;
        for (auto fv : CGAL::vertices_around_face(cgal_mesh.halfedge(f), cgal_mesh)) {
            face_vertices.push_back(vmap[fv]);
        }
        open_mesh.add_face(face_vertices);
	}
}




///==============================================================================//
///                      OpenPolyMesh data and ShapeOp matrix data transfer
///==============================================================================//

void PolyMesh2ShapeOpMatrix(OpenPolyMesh polyMesh, Matrix3Xd & verMat, vector< vector<int> > & faceVerList)
{
    /// Delete the duplicate vertices
    vector<Vector3d> verList;

    int i = 0;
    for (OpenPolyMesh::VertexIter v_it=polyMesh.vertices_begin(); v_it!=polyMesh.vertices_end(); ++v_it)
    {
        Vector3d currVer;
        currVer[0] = polyMesh.point(v_it)[0];
        currVer[1] = polyMesh.point(v_it)[1];
        currVer[2] = polyMesh.point(v_it)[2];
        ++i;

        if (std::find(verList.begin(), verList.end(), currVer) == verList.end())
        {
            verList.push_back(currVer);
        }
    }

    verMat.resize(3, verList.size());

    for (int j = 0; j < verList.size(); ++j)
    {
        verMat(0, j) = verList[j][0];
        verMat(1, j) = verList[j][1];
        verMat(2, j) = verList[j][2];
    }

    /// Find the index for each vertex of a face
    for (OpenPolyMesh::FaceIter f_it=polyMesh.faces_begin(); f_it!=polyMesh.faces_end(); ++f_it)
    {
        OpenPolyMesh::FaceVertexIter fv_it;

        vector<int> currFaceVerList;

        for (fv_it=polyMesh.fv_iter( *f_it ); fv_it.is_valid(); ++fv_it)
        {
            Vector3d currVer;
            currVer[0] = polyMesh.point(fv_it)[0];
            currVer[1] = polyMesh.point(fv_it)[1];
            currVer[2] = polyMesh.point(fv_it)[2];

            int currVerIndex = std::find(verList.begin(), verList.end(), currVer) - verList.begin();

            currFaceVerList.push_back(currVerIndex);
        }

        faceVerList.push_back(currFaceVerList);
    }
}

void PolyMesh2ShapeOpMatrix(OpenPolyMesh polyMesh, Matrix3Xd & verMat, vector< vector<int> > & faceVerList, vector< vector<int> > & edgeVerList, vector<double> & targetLengthList, vector< vector<int> > & angleVerList, vector<double> & targetScaleList)
{
    /// Delete the duplicate vertices
    vector<Vector3d> verList;

    int i = 0;
    for (OpenPolyMesh::VertexIter v_it=polyMesh.vertices_begin(); v_it!=polyMesh.vertices_end(); ++v_it)
    {
        Vector3d currVer;
        currVer[0] = polyMesh.point(v_it)[0];
        currVer[1] = polyMesh.point(v_it)[1];
        currVer[2] = polyMesh.point(v_it)[2];
        ++i;

        if (std::find(verList.begin(), verList.end(), currVer) == verList.end())
        {
            verList.push_back(currVer);
        }
    }

    verMat.resize(3, verList.size());

    for (int j = 0; j < verList.size(); ++j)
    {
        verMat(0, j) = verList[j][0];
        verMat(1, j) = verList[j][1];
        verMat(2, j) = verList[j][2];
    }

    /// Find the index for each vertex of a face
    for (OpenPolyMesh::FaceIter f_it=polyMesh.faces_begin(); f_it!=polyMesh.faces_end(); ++f_it)
    {
        OpenPolyMesh::FaceVertexIter fv_it;

        vector<int> currFaceVerList;

        for (fv_it=polyMesh.fv_iter( *f_it ); fv_it.is_valid(); ++fv_it)
        {
            Vector3d currVer;
            currVer[0] = polyMesh.point(fv_it)[0];
            currVer[1] = polyMesh.point(fv_it)[1];
            currVer[2] = polyMesh.point(fv_it)[2];

            int currVerIndex = std::find(verList.begin(), verList.end(), currVer) - verList.begin();

            currFaceVerList.push_back(currVerIndex);
        }

        faceVerList.push_back(currFaceVerList);
    }

//    dbg(faceVerList);

    /// Find the index for each vertex of an edge
    OpenMesh::EPropHandleT< double > edgeCentroid;
    polyMesh.get_property_handle(edgeCentroid, "edgeClusterCentroid");

    for (OpenPolyMesh::EdgeIter e_it=polyMesh.edges_begin(); e_it!=polyMesh.edges_end(); ++e_it)
    {
        const OpenPolyMesh::Point to   = polyMesh.point(polyMesh.to_vertex_handle(polyMesh.halfedge_handle(e_it,0)));
        const OpenPolyMesh::Point from = polyMesh.point(polyMesh.from_vertex_handle(polyMesh.halfedge_handle(e_it,0)));

        Vector3d v1(to[0], to[1], to[2]);
        Vector3d v2(from[0], from[1], from[2]);

        vector<int> currEdgeVerList;

        int currVerIndex_1 = std::find(verList.begin(), verList.end(), v1) - verList.begin();
        int currVerIndex_2 = std::find(verList.begin(), verList.end(), v2) - verList.begin();

        currEdgeVerList.push_back(currVerIndex_1);
        currEdgeVerList.push_back(currVerIndex_2);

        edgeVerList.push_back(currEdgeVerList);

        targetLengthList.push_back(polyMesh.property(edgeCentroid, *e_it));
    }

//    dbg(targetLengthList);

    /// Find the index for each vertex of a dihedral angle
    for (int m = 0; m < edgeVerList.size(); ++m)
    {
        int id1 = edgeVerList[m][0];
        int id2 = edgeVerList[m][1];

        vector<vector<int>> currFaces;

        for (int k = 0; k < faceVerList.size(); ++k)
        {
            if (find(faceVerList[k].begin(), faceVerList[k].end(), id1) != faceVerList[k].end() && find(faceVerList[k].begin(), faceVerList[k].end(), id2) != faceVerList[k].end())
            {
                currFaces.push_back(faceVerList[k]);
            }
        }

//        cout << "currFaces size: " << currFaces.size() << endl;

        if (currFaces.size() != 2)
            continue;

        vector<int> currAngleVerList;
        currAngleVerList.push_back(id1);
        currAngleVerList.push_back(id2);

        bool flag = false;

        for (int j = 0; j < currFaces[0].size(); ++j)
        {
            if (find(currAngleVerList.begin(), currAngleVerList.end(), currFaces[0][j]) != currAngleVerList.end())
            {
                continue;
            }

            currAngleVerList.push_back(currFaces[0][j]);

            for (int f = 0; f < currFaces[1].size(); ++f)
            {
                if (find(currAngleVerList.begin(), currAngleVerList.end(), currFaces[1][f]) != currAngleVerList.end())
                {
                    continue;
                }

                currAngleVerList.push_back(currFaces[1][f]);

//                cout << "currAngleVerList: ";
//                for (int t = 0; t < currAngleVerList.size(); ++t)
//                {
//                    cout << currAngleVerList[t] << " ";
//                }
//                cout << endl;

                angleVerList.push_back(currAngleVerList);

                flag = true;
                break;

//                currAngleVerList.erase(currAngleVerList.begin() + currAngleVerList.size() - 1);

//                cout << "Erased." << endl;
            }

            if (flag)
                break;

//            currAngleVerList.erase(currAngleVerList.end());
        }
    }

    /// Find target scale for each angle
    OpenMesh::EPropHandleT< double > angleCentroid;
    polyMesh.get_property_handle(angleCentroid, "angleClusterCentroid");

    OpenMesh::EPropHandleT< double > dihedralAngle;
    polyMesh.get_property_handle(dihedralAngle, "dihedralAngle");

//    for (OpenPolyMesh::EdgeIter e_it=polyMesh.edges_begin(); e_it!=polyMesh.edges_end(); ++e_it)
//    {
//        dbg(polyMesh.property(dihedralAngle, *e_it));
//        dbg(polyMesh.property(angleCentroid, *e_it));
//        dbg(polyMesh.property(dihedralAngle, *e_it) / polyMesh.property(angleCentroid, *e_it));
//    }

//    dbg(angleVerList);

    for (int k = 0; k < angleVerList.size(); ++k)
    {
        for (OpenPolyMesh::EdgeIter e_it=polyMesh.edges_begin(); e_it!=polyMesh.edges_end(); ++e_it)
        {
            const OpenPolyMesh::Point to = polyMesh.point(polyMesh.to_vertex_handle(polyMesh.halfedge_handle(e_it, 0)));
            const OpenPolyMesh::Point from = polyMesh.point(polyMesh.from_vertex_handle(polyMesh.halfedge_handle(e_it, 0)));

            Vector3d v1(to[0], to[1], to[2]);
            Vector3d v2(from[0], from[1], from[2]);

            if ((verList[angleVerList[k][0]] == v1 && verList[angleVerList[k][1]] == v2) || (verList[angleVerList[k][1]] == v1 && verList[angleVerList[k][0]] == v2))
            {
                targetScaleList.push_back(polyMesh.property(dihedralAngle, *e_it) / polyMesh.property(angleCentroid, *e_it));
                break;
            }
        }
    }

//    dbg(targetScaleList);
}

void PolyMesh2ShapeOpMatrix(OpenPolyMesh polyMesh, Matrix3Xd & verMat,
                            vector< vector<int> > & faceVerList,
                            vector< vector<int> > & edgeVerList,vector<double> & targetLengthList,
                            vector< vector<int> > & angleVerList, vector<double> & targetScaleList,
                            vector< vector<int> > & diagonalVerList, vector<double> & targetDiagonalList)
{
    /// Delete the duplicate vertices
    vector<Vector3d> verList;

    int i = 0;
    for (OpenPolyMesh::VertexIter v_it=polyMesh.vertices_begin(); v_it!=polyMesh.vertices_end(); ++v_it)
    {
        Vector3d currVer;
        currVer[0] = polyMesh.point(v_it)[0];
        currVer[1] = polyMesh.point(v_it)[1];
        currVer[2] = polyMesh.point(v_it)[2];
        ++i;

        if (std::find(verList.begin(), verList.end(), currVer) == verList.end())
        {
            verList.push_back(currVer);
        }
    }

    verMat.resize(3, verList.size());

    for (int j = 0; j < verList.size(); ++j)
    {
        verMat(0, j) = verList[j][0];
        verMat(1, j) = verList[j][1];
        verMat(2, j) = verList[j][2];
    }

    /// Find the index for each vertex of a face
    for (OpenPolyMesh::FaceIter f_it=polyMesh.faces_begin(); f_it!=polyMesh.faces_end(); ++f_it)
    {
        OpenPolyMesh::FaceVertexIter fv_it;

        vector<int> currFaceVerList;

        for (fv_it=polyMesh.fv_iter( *f_it ); fv_it.is_valid(); ++fv_it)
        {
            Vector3d currVer;
            currVer[0] = polyMesh.point(fv_it)[0];
            currVer[1] = polyMesh.point(fv_it)[1];
            currVer[2] = polyMesh.point(fv_it)[2];

            int currVerIndex = std::find(verList.begin(), verList.end(), currVer) - verList.begin();

            currFaceVerList.push_back(currVerIndex);
        }

        faceVerList.push_back(currFaceVerList);
    }

    /// Find the index for each vertex of an edge
    OpenMesh::EPropHandleT< double > edgeCentroid;
    polyMesh.get_property_handle(edgeCentroid, "edgeClusterCentroid");

    for (OpenPolyMesh::EdgeIter e_it=polyMesh.edges_begin(); e_it!=polyMesh.edges_end(); ++e_it)
    {
        const OpenPolyMesh::Point to   = polyMesh.point(polyMesh.to_vertex_handle(polyMesh.halfedge_handle(e_it,0)));
        const OpenPolyMesh::Point from = polyMesh.point(polyMesh.from_vertex_handle(polyMesh.halfedge_handle(e_it,0)));

        Vector3d v1(to[0], to[1], to[2]);
        Vector3d v2(from[0], from[1], from[2]);

        vector<int> currEdgeVerList;

        int currVerIndex_1 = std::find(verList.begin(), verList.end(), v1) - verList.begin();
        int currVerIndex_2 = std::find(verList.begin(), verList.end(), v2) - verList.begin();

        currEdgeVerList.push_back(currVerIndex_1);
        currEdgeVerList.push_back(currVerIndex_2);

        edgeVerList.push_back(currEdgeVerList);

        targetLengthList.push_back(polyMesh.property(edgeCentroid, *e_it));
    }

    /// Find the index for each vertex of a dihedral angle
    for (int m = 0; m < edgeVerList.size(); ++m)
    {
        int id1 = edgeVerList[m][0];
        int id2 = edgeVerList[m][1];

        vector<vector<int>> currFaces;

        for (int k = 0; k < faceVerList.size(); ++k)
        {
            if (find(faceVerList[k].begin(), faceVerList[k].end(), id1) != faceVerList[k].end() && find(faceVerList[k].begin(), faceVerList[k].end(), id2) != faceVerList[k].end())
            {
                currFaces.push_back(faceVerList[k]);
            }
        }

//        cout << "currFaces size: " << currFaces.size() << endl;

        if (currFaces.size() != 2)
            continue;

        vector<int> currAngleVerList;
        currAngleVerList.push_back(id1);
        currAngleVerList.push_back(id2);

        for (int j = 0; j < currFaces[0].size(); ++j)
        {
            if (find(currAngleVerList.begin(), currAngleVerList.end(), currFaces[0][j]) != currAngleVerList.end())
            {
                continue;
            }

            currAngleVerList.push_back(currFaces[0][j]);

            for (int f = 0; f < currFaces[1].size(); ++f)
            {
                if (find(currAngleVerList.begin(), currAngleVerList.end(), currFaces[1][f]) != currAngleVerList.end())
                {
                    continue;
                }
                currAngleVerList.push_back(currFaces[1][f]);

                angleVerList.push_back(currAngleVerList);

                currAngleVerList.pop_back();
            }

            currAngleVerList.pop_back();
        }
    }

    /// Find target scale for each angle
    OpenMesh::EPropHandleT< double > angleCentroid;
    polyMesh.get_property_handle(angleCentroid, "angleClusterCentroid");

    OpenMesh::EPropHandleT< double > dihedralAngle;
    polyMesh.get_property_handle(dihedralAngle, "dihedralAngle");

    for (int k = 0; k < angleVerList.size(); ++k)
    {
        for (OpenPolyMesh::EdgeIter e_it=polyMesh.edges_begin(); e_it!=polyMesh.edges_end(); ++e_it)
        {
            const OpenPolyMesh::Point to = polyMesh.point(polyMesh.to_vertex_handle(polyMesh.halfedge_handle(e_it, 0)));
            const OpenPolyMesh::Point from = polyMesh.point(polyMesh.from_vertex_handle(polyMesh.halfedge_handle(e_it, 0)));

            Vector3d v1(to[0], to[1], to[2]);
            Vector3d v2(from[0], from[1], from[2]);

            if ((verList[angleVerList[k][0]] == v1 && verList[angleVerList[k][1]] == v2) || (verList[angleVerList[k][1]] == v1 && verList[angleVerList[k][0]] == v2))
            {
                targetScaleList.push_back(polyMesh.property(dihedralAngle, *e_it) / polyMesh.property(angleCentroid, *e_it));
                break;
            }
        }
    }

    /// Find the index of each vertex of each diagonal && targetDiagonalList
    // Get diagonalList to each face
    OpenMesh::FPropHandleT< vector<std::tuple<Vector3d, Vector3d, double>> > diagonalList;
    polyMesh.get_property_handle(diagonalList, "diagonalList");

    // Get clusterLabel to each face
    OpenMesh::FPropHandleT< int > clusteringLabel;
    polyMesh.get_property_handle(clusteringLabel, "clusteringLabel");

    // Get diagonalClusterCentroidList to mesh
    OpenMesh::MPropHandleT< vector<vector<double>> > diagonalClusterCentroidList;
    polyMesh.get_property_handle(diagonalClusterCentroidList, "diagonalClusterCentroidList");

    for (OpenPolyMesh::FaceIter f_it=polyMesh.faces_begin(); f_it!=polyMesh.faces_end(); ++f_it)
    {
        auto currTupleList = polyMesh.property(diagonalList, *f_it);

        int currLabel = polyMesh.property(clusteringLabel, *f_it);

        for (int k = 0; k < currTupleList.size(); ++k)
        {
            vector<int> currVerList;
            double currTarget;

            Vector3d p1 = std::get<0>(currTupleList[k]);
            Vector3d p2 = std::get<1>(currTupleList[k]);

            int p1_id = find(verList.begin(), verList.end(), p1) - verList.begin();
            int p2_id = find(verList.begin(), verList.end(), p2) - verList.begin();

            currVerList.push_back(p1_id);
            currVerList.push_back(p2_id);

            currTarget = polyMesh.property(diagonalClusterCentroidList)[currLabel][k];

            diagonalVerList.push_back(currVerList);
            targetDiagonalList.push_back(currTarget);
        }
    }
}

void PolyMesh2ShapeOpMatrix(OpenPolyMesh polyMesh, Matrix3Xd & verMat,
                            vector< vector<int> > & faceVerList,
                            vector< vector<int> > & edgeVerList,vector<double> & targetLengthList,
                            vector< vector<int> > & angleVerList, vector<double> & targetScaleList,
                            vector< vector<int> > & diagonalVerList, vector<double> & targetDiagonalList,
                            int & worstFabVer, vector< vector<int> > & worstPolygonEdgeList, vector< vector<int> > & worstDiagonal,
                            vector<int> & worstPlanarityVerList, vector< vector<int> > & worstDihedralAngleVerList)
{
    // Get worstFabVerHandle to mesh
    OpenMesh::MPropHandleT< OpenPolyMesh::VertexHandle > worstFabVerHandle;
    polyMesh.get_property_handle(worstFabVerHandle, "worstFabVerHandle");

    // Get worstPolygonSimiFaceHandle to mesh
    OpenMesh::MPropHandleT< OpenPolyMesh::FaceHandle > worstPolygonSimiFaceHandle;
    polyMesh.get_property_handle(worstPolygonSimiFaceHandle, "worstPolygonSimiFaceHandle");

    // Get worstPlanarFaceHandle to mesh
    OpenMesh::MPropHandleT< OpenPolyMesh::FaceHandle > worstPlanarFaceHandle;
    polyMesh.get_property_handle(worstPlanarFaceHandle, "worstPlanarFaceHandle");

    // Get worstDihedralAngleEdgeHandle to mesh
    OpenMesh::MPropHandleT< OpenPolyMesh::EdgeHandle > worstDihedralAngleEdgeHandle;
    polyMesh.get_property_handle(worstDihedralAngleEdgeHandle, "worstDihedralAngleEdgeHandle");

    /// Delete the duplicate vertices
    /// Get worstFabVer
    vector<Vector3d> verList;

    int i = 0;
    for (OpenPolyMesh::VertexIter v_it=polyMesh.vertices_begin(); v_it!=polyMesh.vertices_end(); ++v_it)
    {
        Vector3d currVer;
        currVer[0] = polyMesh.point(v_it)[0];
        currVer[1] = polyMesh.point(v_it)[1];
        currVer[2] = polyMesh.point(v_it)[2];
        ++i;

        if (std::find(verList.begin(), verList.end(), currVer) == verList.end())
        {
            verList.push_back(currVer);
        }

        if (polyMesh.property(worstFabVerHandle) == *v_it)
        {
            worstFabVer = i;
        }
    }

    verMat.resize(3, verList.size());

    for (int j = 0; j < verList.size(); ++j)
    {
        verMat(0, j) = verList[j][0];
        verMat(1, j) = verList[j][1];
        verMat(2, j) = verList[j][2];
    }

    /// Find the index for each vertex of a face
    /// Get worstPlanarityVerList
    for (OpenPolyMesh::FaceIter f_it=polyMesh.faces_begin(); f_it!=polyMesh.faces_end(); ++f_it)
    {
        OpenPolyMesh::FaceVertexIter fv_it;

        vector<int> currFaceVerList;

        for (fv_it=polyMesh.fv_iter( *f_it ); fv_it.is_valid(); ++fv_it)
        {
            Vector3d currVer;
            currVer[0] = polyMesh.point(fv_it)[0];
            currVer[1] = polyMesh.point(fv_it)[1];
            currVer[2] = polyMesh.point(fv_it)[2];

            int currVerIndex = std::find(verList.begin(), verList.end(), currVer) - verList.begin();

            currFaceVerList.push_back(currVerIndex);
        }

        if (polyMesh.property(worstPlanarFaceHandle) == *f_it)
        {
            worstPlanarityVerList = currFaceVerList;
        }

        faceVerList.push_back(currFaceVerList);
    }

    /// Find the index for each vertex of an edge
    /// Get worstDihedralAngleEdge

    vector<int> worstDihedralAngleEdge;

    OpenMesh::EPropHandleT< double > edgeCentroid;
    polyMesh.get_property_handle(edgeCentroid, "edgeClusterCentroid");

    for (OpenPolyMesh::EdgeIter e_it=polyMesh.edges_begin(); e_it!=polyMesh.edges_end(); ++e_it)
    {
        const OpenPolyMesh::Point to   = polyMesh.point(polyMesh.to_vertex_handle(polyMesh.halfedge_handle(e_it,0)));
        const OpenPolyMesh::Point from = polyMesh.point(polyMesh.from_vertex_handle(polyMesh.halfedge_handle(e_it,0)));

        Vector3d v1(to[0], to[1], to[2]);
        Vector3d v2(from[0], from[1], from[2]);

        vector<int> currEdgeVerList;

        int currVerIndex_1 = std::find(verList.begin(), verList.end(), v1) - verList.begin();
        int currVerIndex_2 = std::find(verList.begin(), verList.end(), v2) - verList.begin();

        currEdgeVerList.push_back(currVerIndex_1);
        currEdgeVerList.push_back(currVerIndex_2);

        edgeVerList.push_back(currEdgeVerList);

        targetLengthList.push_back(polyMesh.property(edgeCentroid, *e_it));

        if (polyMesh.property(worstDihedralAngleEdgeHandle) == *e_it)
        {
            worstDihedralAngleEdge = currEdgeVerList;
        }
    }

    /// Find the index for each vertex of a dihedral angle
    /// Get worstDihedralAngle
    for (int m = 0; m < edgeVerList.size(); ++m)
    {
        bool isWorstDihedralAngle = false;

        if (worstDihedralAngleEdge == edgeVerList[m])
        {
            isWorstDihedralAngle = true;
        }

        int id1 = edgeVerList[m][0];
        int id2 = edgeVerList[m][1];

        vector<vector<int>> currFaces;

        for (int k = 0; k < faceVerList.size(); ++k)
        {
            if (find(faceVerList[k].begin(), faceVerList[k].end(), id1) != faceVerList[k].end() && find(faceVerList[k].begin(), faceVerList[k].end(), id2) != faceVerList[k].end())
            {
                currFaces.push_back(faceVerList[k]);
            }
        }

        if (currFaces.size() != 2)
            continue;

        vector<int> currAngleVerList;
        currAngleVerList.push_back(id1);
        currAngleVerList.push_back(id2);

        for (int j = 0; j < currFaces[0].size(); ++j)
        {
            if (find(currAngleVerList.begin(), currAngleVerList.end(), currFaces[0][j]) != currAngleVerList.end())
            {
                continue;
            }

            currAngleVerList.push_back(currFaces[0][j]);

            for (int f = 0; f < currFaces[1].size(); ++f)
            {
                if (find(currAngleVerList.begin(), currAngleVerList.end(), currFaces[1][f]) != currAngleVerList.end())
                {
                    continue;
                }

                currAngleVerList.push_back(currFaces[1][f]);

                angleVerList.push_back(currAngleVerList);

                if (isWorstDihedralAngle)
                {
                    worstDihedralAngleVerList.push_back(currAngleVerList);
                }

                currAngleVerList.pop_back();
            }

            currAngleVerList.pop_back();
        }
    }

    /// Find target scale for each angle
    OpenMesh::EPropHandleT< double > angleCentroid;
    polyMesh.get_property_handle(angleCentroid, "angleClusterCentroid");

    OpenMesh::EPropHandleT< double > dihedralAngle;
    polyMesh.get_property_handle(dihedralAngle, "dihedralAngle");

    for (int k = 0; k < angleVerList.size(); ++k)
    {
        for (OpenPolyMesh::EdgeIter e_it=polyMesh.edges_begin(); e_it!=polyMesh.edges_end(); ++e_it)
        {
            const OpenPolyMesh::Point to = polyMesh.point(polyMesh.to_vertex_handle(polyMesh.halfedge_handle(e_it, 0)));
            const OpenPolyMesh::Point from = polyMesh.point(polyMesh.from_vertex_handle(polyMesh.halfedge_handle(e_it, 0)));

            Vector3d v1(to[0], to[1], to[2]);
            Vector3d v2(from[0], from[1], from[2]);

            if ((verList[angleVerList[k][0]] == v1 && verList[angleVerList[k][1]] == v2) || (verList[angleVerList[k][1]] == v1 && verList[angleVerList[k][0]] == v2))
            {
                targetScaleList.push_back(polyMesh.property(dihedralAngle, *e_it) / polyMesh.property(angleCentroid, *e_it));
                break;
            }
        }
    }

    /// Find the index of each vertex of each diagonal and targetDiagonalList
    /// Get worstPolygonEdgeList and worstDiagonal

    // Get diagonalList to each face
    OpenMesh::FPropHandleT< vector<std::tuple<Vector3d, Vector3d, double>> > diagonalList;
    polyMesh.get_property_handle(diagonalList, "diagonalList");

    // Get clusterLabel to each face
    OpenMesh::FPropHandleT< int > clusteringLabel;
    polyMesh.get_property_handle(clusteringLabel, "clusteringLabel");

    // Get diagonalClusterCentroidList to mesh
    OpenMesh::MPropHandleT< vector<vector<double>> > diagonalClusterCentroidList;
    polyMesh.get_property_handle(diagonalClusterCentroidList, "diagonalClusterCentroidList");

    for (OpenPolyMesh::FaceIter f_it=polyMesh.faces_begin(); f_it!=polyMesh.faces_end(); ++f_it)
    {
        auto currTupleList = polyMesh.property(diagonalList, *f_it);

        int currLabel = polyMesh.property(clusteringLabel, *f_it);

        for (int k = 0; k < currTupleList.size(); ++k)
        {
            vector<int> currVerList;
            double currTarget;

            Vector3d p1 = std::get<0>(currTupleList[k]);
            Vector3d p2 = std::get<1>(currTupleList[k]);

            int p1_id = find(verList.begin(), verList.end(), p1) - verList.begin();
            int p2_id = find(verList.begin(), verList.end(), p2) - verList.begin();

            currVerList.push_back(p1_id);
            currVerList.push_back(p2_id);

            currTarget = polyMesh.property(diagonalClusterCentroidList)[currLabel][k];

            diagonalVerList.push_back(currVerList);
            targetDiagonalList.push_back(currTarget);

            if (polyMesh.property(worstPolygonSimiFaceHandle) == *f_it) {
                worstDiagonal.push_back(currVerList);
            }


            if (polyMesh.property(worstPolygonSimiFaceHandle) == *f_it) {
                OpenPolyMesh::FaceEdgeIter fe_it;

                for (fe_it = polyMesh.fe_iter(*f_it); fe_it.is_valid(); ++fe_it)
                {
                    const OpenPolyMesh::Point currPolyTo   = polyMesh.point(polyMesh.to_vertex_handle(polyMesh.halfedge_handle(*fe_it,0)));
                    const OpenPolyMesh::Point currPolyFrom = polyMesh.point(polyMesh.from_vertex_handle(polyMesh.halfedge_handle(*fe_it,0)));

                    Vector3d currTo = PolyMeshPoint2EigenVector3d(currPolyTo);
                    Vector3d currFrom = PolyMeshPoint2EigenVector3d(currPolyFrom);

                    vector<int> currEdgeVerList;

                    currEdgeVerList.push_back(find(verList.begin(), verList.end(), currTo) - verList.begin());
                    currEdgeVerList.push_back(find(verList.begin(), verList.end(), currFrom) - verList.begin());

                    if (find(edgeVerList.begin(), edgeVerList.end(), currEdgeVerList) != edgeVerList.end())
                    {
                        worstPolygonEdgeList.push_back(currEdgeVerList);
                    }
                    else{
                        currEdgeVerList.push_back(currEdgeVerList[0]);
                        currEdgeVerList.erase(currEdgeVerList.begin());
                        worstPolygonEdgeList.push_back(currEdgeVerList);
                    }
                }
            }


        }
    }
}

void ShapeOpMatrix2PolyMesh(OpenPolyMesh & polyMesh, Matrix3Xd verMat, vector< vector<int> > faceVerList)
{
    std::vector<OpenPolyMesh::VertexHandle>  face_vhandles;

    const int verNum = verMat.cols();
    std::vector<OpenPolyMesh::VertexHandle> vHandle(verNum);

    // Add vertices
    for (int i = 0; i < verMat.cols(); ++i)
    {
        vHandle[i] = polyMesh.add_vertex(OpenPolyMesh::Point(verMat(0, i),verMat(1, i),verMat(2, i)));
    }

    // Add faces
    for (int i = 0; i < faceVerList.size(); ++i)
    {
        face_vhandles.clear();
        for (int j = 0; j < faceVerList[i].size(); ++j)
        {
            face_vhandles.push_back(vHandle[faceVerList[i][j]]);
        }

        polyMesh.add_face(face_vhandles);
    }
}

void ShapeOpMatrix2VerList(Matrix3Xd verMat, vector<Vector3d> & verList)
{
    verList.clear();

    for (int i = 0; i < verMat.cols(); ++i)
    {
        Vector3d curr;
        curr[0] = verMat(0, i);
        curr[1] = verMat(1, i);
        curr[2] = verMat(2, i);

        verList.push_back(curr);
    }
}

void ShapeOpMatrix2OriPolyMesh(OpenPolyMesh & polyMesh, Matrix3Xd verMat)
{
    int i = 0;
    for (OpenPolyMesh::VertexIter v_it=polyMesh.vertices_begin(); v_it!=polyMesh.vertices_end(); ++v_it)
    {
        polyMesh.set_point(*v_it, OpenPolyMesh::Point(float(verMat(0, i)), float(verMat(1, i)), float(verMat(2, i))));
//        dbg(OpenPolyMesh::Point(float(verMat(0, i)), float(verMat(1, i)), float(verMat(2, i))));
        ++i;
    }
}




///==============================================================================//
///                             OpenPolyMesh property transfer
///==============================================================================//

OpenPolyMesh::HalfedgeHandle FindHalfedge(const OpenPolyMesh & m, OpenPolyMesh::VertexHandle v1, OpenPolyMesh::VertexHandle v2)
{
    OpenPolyMesh::HalfedgeHandle heh = m.find_halfedge(v1, v2);
    if (heh.is_valid()) {
        return heh;
    }
    else {
        return OpenPolyMesh::InvalidHalfedgeHandle;
    }
}

OpenPolyMesh::EdgeHandle FindEdge(const OpenPolyMesh& m, OpenPolyMesh::VertexHandle v1, OpenPolyMesh::VertexHandle v2)
{
    OpenPolyMesh::HalfedgeHandle heh = m.find_halfedge(v1, v2);
    if (heh.is_valid()) {
        return m.edge_handle(heh);
    }
    else {
        return OpenPolyMesh::InvalidEdgeHandle;
    }
}

void NormalListPropertyTransfer(OpenPolyMesh * polyMesh, OpenPolyMesh * triMesh)
{
    // Add normalList to each half edge
    OpenMesh::HPropHandleT< vector<Vector3d> > normalList;
    triMesh->add_property( normalList ,"normalList");

    for (OpenPolyMesh::FaceIter f_it=triMesh->faces_begin(); f_it!=triMesh->faces_end(); ++f_it)
    {
        OpenPolyMesh::FaceVertexIter fv_it;

        for (fv_it=triMesh->fv_iter( *f_it ); fv_it.is_valid(); ++fv_it) {
            auto curr_it = fv_it;
            OpenPolyMesh::VertexHandle v1 = curr_it;
            OpenPolyMesh::VertexHandle v2 = curr_it++;

            if (!v2.is_valid())
                v2=triMesh->fv_iter( *f_it );

            if (FindHalfedge(*polyMesh, v1, v2) != OpenPolyMesh::InvalidHalfedgeHandle)
            {
                OpenMesh::HPropHandleT< vector<Vector3d> > currPolyMeshNormalList;
                polyMesh->get_property_handle(currPolyMeshNormalList, "normalList");

                OpenMesh::HPropHandleT< vector<Vector3d> > currTriMeshNormalList;
                triMesh->get_property_handle(currTriMeshNormalList, "normalList");

                triMesh->property(currTriMeshNormalList, FindHalfedge(*triMesh, v1, v2)) = polyMesh->property(currPolyMeshNormalList, FindHalfedge(*polyMesh, v1, v2));

                cout << "currNormal: " << triMesh->property(currTriMeshNormalList, FindHalfedge(*triMesh, v1, v2))[0] << endl;
            }
            else
            {
                vector<Vector3d> emptyList;
                OpenMesh::HPropHandleT< vector<Vector3d> > currTriMeshNormalList;
                triMesh->get_property_handle(currTriMeshNormalList, "normalList");

                triMesh->property(currTriMeshNormalList, FindHalfedge(*triMesh, v1, v2)) = emptyList;
            }
        }
    }
}

void EdgeNormalPropertyTransfer(OpenPolyMesh * polyMesh, OpenPolyMesh * triMesh)
{
    // Add normal to each edge
    OpenMesh::EPropHandleT< Vector3d > normal;
    triMesh->add_property( normal ,"normal");

    for (OpenPolyMesh::EdgeIter e_it=triMesh->edges_begin(); e_it!=triMesh->edges_end(); ++e_it)
    {
        const OpenPolyMesh::Point to   = triMesh->point(triMesh->to_vertex_handle(triMesh->halfedge_handle(e_it,0)));
        const OpenPolyMesh::Point from = triMesh->point(triMesh->from_vertex_handle(triMesh->halfedge_handle(e_it,0)));

        for (OpenPolyMesh::EdgeIter e_it_2=polyMesh->edges_begin(); e_it_2!=polyMesh->edges_end(); ++e_it_2)
        {
            const OpenPolyMesh::Point currTo   = polyMesh->point(polyMesh->to_vertex_handle(polyMesh->halfedge_handle(e_it_2,0)));
            const OpenPolyMesh::Point currFrom = polyMesh->point(polyMesh->from_vertex_handle(polyMesh->halfedge_handle(e_it_2,0)));

            if ((currTo == to && currFrom == from) || (currTo == from && currFrom == to))
            {
                OpenMesh::EPropHandleT< Vector3d > polyEdgeNormal;
                polyMesh->get_property_handle( polyEdgeNormal ,"normal");

                triMesh->property(normal, *e_it) = polyMesh->property(polyEdgeNormal, *e_it_2);

//                cout << "CurrNormal: " << endl << triMesh->property(normal, *e_it) << endl;
            }
        }
    }
}

void PlanarityPropertyTransfer(OpenPolyMesh * polyMesh, OpenPolyMesh * triMesh)
{
    // Add planarity to each face
    OpenMesh::FPropHandleT< double > triPlanarity;
    triMesh->add_property( triPlanarity ,"facePlanarity");

    // Get planarity to each face
    OpenMesh::FPropHandleT< double > polyPlanarity;
    polyMesh->get_property_handle(polyPlanarity, "facePlanarity");

    for (OpenPolyMesh::FaceIter f_it=triMesh->faces_begin(); f_it!=triMesh->faces_end(); ++f_it)
    {
        OpenPolyMesh::FaceVertexIter fv_it;

        vector< Vector3d > currFaceVerList;

        for (fv_it=triMesh->fv_iter( *f_it ); fv_it.is_valid(); ++fv_it)
        {
            Vector3d currVer;
            currVer[0] = triMesh->point(fv_it)[0];
            currVer[1] = triMesh->point(fv_it)[1];
            currVer[2] = triMesh->point(fv_it)[2];

            currFaceVerList.push_back(currVer);
        }

        for (OpenPolyMesh::FaceIter f_it_poly=polyMesh->faces_begin(); f_it_poly!=polyMesh->faces_end(); ++f_it_poly)
        {
            OpenPolyMesh::FaceVertexIter fv_it_poly;

            vector< Vector3d > currFaceVerList_poly;

            for (fv_it_poly=polyMesh->fv_iter( *f_it_poly ); fv_it_poly.is_valid(); ++fv_it_poly)
            {
                Vector3d currVer;
                currVer[0] = triMesh->point(fv_it_poly)[0];
                currVer[1] = triMesh->point(fv_it_poly)[1];
                currVer[2] = triMesh->point(fv_it_poly)[2];

                currFaceVerList_poly.push_back(currVer);
            }

            if (find(currFaceVerList_poly.begin(), currFaceVerList_poly.end(), currFaceVerList[0]) != currFaceVerList_poly.end()
            && find(currFaceVerList_poly.begin(), currFaceVerList_poly.end(), currFaceVerList[1]) != currFaceVerList_poly.end()
            && find(currFaceVerList_poly.begin(), currFaceVerList_poly.end(), currFaceVerList[2]) != currFaceVerList_poly.end() )
            {
                triMesh->property(triPlanarity, *f_it) = polyMesh->property(polyPlanarity, *f_it_poly);
//                cout << "Done." << endl;
//                cout << "currPlanarity: " << polyMesh->property(polyPlanarity, *f_it_poly)<< endl;
            }
        }
    }
}

void ClusteringLabelPropertyTransfer(OpenPolyMesh * polyMesh, OpenPolyMesh * triMesh)
{
    // Add clusteringLabel to each face
    OpenMesh::FPropHandleT< int > triLabel;
    triMesh->add_property( triLabel ,"clusteringLabel");

    // Get clusteringLabel to each face
    OpenMesh::FPropHandleT< int > polyLabel;
    polyMesh->get_property_handle(polyLabel, "clusteringLabel");

    for (OpenPolyMesh::FaceIter f_it=triMesh->faces_begin(); f_it!=triMesh->faces_end(); ++f_it)
    {
        OpenPolyMesh::FaceVertexIter fv_it;

        vector< Vector3d > currFaceVerList;

        for (fv_it=triMesh->fv_iter( *f_it ); fv_it.is_valid(); ++fv_it)
        {
            Vector3d currVer;
            currVer[0] = triMesh->point(*fv_it)[0];
            currVer[1] = triMesh->point(*fv_it)[1];
            currVer[2] = triMesh->point(*fv_it)[2];

            currFaceVerList.push_back(currVer);
        }

        for (OpenPolyMesh::FaceIter f_it_poly=polyMesh->faces_begin(); f_it_poly!=polyMesh->faces_end(); ++f_it_poly)
        {
            OpenPolyMesh::FaceVertexIter fv_it_poly;

            vector< Vector3d > currFaceVerList_poly;

            for (fv_it_poly=polyMesh->fv_iter( *f_it_poly ); fv_it_poly.is_valid(); ++fv_it_poly)
            {
                Vector3d currVer;
                currVer[0] = triMesh->point(*fv_it_poly)[0];
                currVer[1] = triMesh->point(*fv_it_poly)[1];
                currVer[2] = triMesh->point(*fv_it_poly)[2];

                currFaceVerList_poly.push_back(currVer);
            }

            if (find(currFaceVerList_poly.begin(), currFaceVerList_poly.end(), currFaceVerList[0]) != currFaceVerList_poly.end()
                && find(currFaceVerList_poly.begin(), currFaceVerList_poly.end(), currFaceVerList[1]) != currFaceVerList_poly.end()
                && find(currFaceVerList_poly.begin(), currFaceVerList_poly.end(), currFaceVerList[2]) != currFaceVerList_poly.end() )
            {
                triMesh->property(triLabel, *f_it) = polyMesh->property(polyLabel, *f_it_poly);
//                cout << "currLabel: " << triMesh->property(triLabel, *f_it) << endl;
            }
        }
    }
}

void BlockClusteringLabelPropertyTransfer(OpenPolyMesh * polyMesh, OpenPolyMesh * triMesh)
{
    // Add blockClusteringLabel to each face
    OpenMesh::FPropHandleT< int > triBlockClusteringLabel;

    if (!triMesh->get_property_handle(triBlockClusteringLabel, "blockClusteringLabel"))
        triMesh->add_property(triBlockClusteringLabel, "blockClusteringLabel");
    else
        triMesh->get_property_handle(triBlockClusteringLabel, "blockClusteringLabel");

    // Get blockClusteringLabel to each face
    OpenMesh::FPropHandleT< int > polyBlockClusteringLabel;
    polyMesh->get_property_handle(polyBlockClusteringLabel, "blockClusteringLabel");

    for (OpenPolyMesh::FaceIter f_it=triMesh->faces_begin(); f_it!=triMesh->faces_end(); ++f_it)
    {
        OpenPolyMesh::FaceVertexIter fv_it;

        vector< Vector3d > currFaceVerList;

        for (fv_it=triMesh->fv_iter( *f_it ); fv_it.is_valid(); ++fv_it)
        {
            Vector3d currVer;
            currVer[0] = triMesh->point(*fv_it)[0];
            currVer[1] = triMesh->point(*fv_it)[1];
            currVer[2] = triMesh->point(*fv_it)[2];

            currFaceVerList.push_back(currVer);
        }

        for (OpenPolyMesh::FaceIter f_it_poly=polyMesh->faces_begin(); f_it_poly!=polyMesh->faces_end(); ++f_it_poly)
        {
            OpenPolyMesh::FaceVertexIter fv_it_poly;

            vector< Vector3d > currFaceVerList_poly;

            for (fv_it_poly=polyMesh->fv_iter( *f_it_poly ); fv_it_poly.is_valid(); ++fv_it_poly)
            {
                Vector3d currVer;
                currVer[0] = triMesh->point(*fv_it_poly)[0];
                currVer[1] = triMesh->point(*fv_it_poly)[1];
                currVer[2] = triMesh->point(*fv_it_poly)[2];

                currFaceVerList_poly.push_back(currVer);
            }

            if (find(currFaceVerList_poly.begin(), currFaceVerList_poly.end(), currFaceVerList[0]) != currFaceVerList_poly.end()
                && find(currFaceVerList_poly.begin(), currFaceVerList_poly.end(), currFaceVerList[1]) != currFaceVerList_poly.end()
                && find(currFaceVerList_poly.begin(), currFaceVerList_poly.end(), currFaceVerList[2]) != currFaceVerList_poly.end() )
            {
                triMesh->property(triBlockClusteringLabel, *f_it) = polyMesh->property(polyBlockClusteringLabel, *f_it_poly);
//                cout << "currLabel: " << triMesh->property(triBlockClusteringLabel, *f_it) << endl;
            }
        }
    }
}

void ConvertPolyMeshToOpenMesh(const PolyMesh<double>& poly_mesh, OpenPolyMesh& open_mesh)
{

    open_mesh.clear();

    // Add vertices
    std::vector<OpenMesh::VertexHandle> vertex_handles;
    for (const auto& vertex : poly_mesh.vertexList) {
        OpenMesh::VertexHandle vh = open_mesh.add_vertex(OpenPolyMesh::Point(vertex->pos[0], vertex->pos[1], vertex->pos[2]));
        vertex_handles.push_back(vh);
    }

    // Add faces
    for (const auto& face : poly_mesh.polyList) {
        std::vector<OpenMesh::VertexHandle> face_vhandles;
        for (const auto& faceVertex : face->vers) {
            face_vhandles.push_back(vertex_handles[faceVertex->verID]);
        }
		//cout << "Face size: " << face_vhandles.size() << endl;
        open_mesh.add_face(face_vhandles);
    } 

}

void ConvertOpenMeshToPolyMesh(OpenPolyMesh open_mesh, PolyMesh<double>& poly_mesh)
{
    if (0) // notice this method convert polygon face to triangle face
    {
        MatrixXd V;
        MatrixXi F;
        PolyMesh2Matrix(open_mesh, V, F);

        poly_mesh.fromEigenMesh(V, Eigen::MatrixXd::Zero(V.rows(), 2), F);
    }
    else
    {
        // keep polygonal face
        // use the existing readObj method for converting

        vector<vector<double>> vertex;
        vertex.resize(open_mesh.n_vertices());
        //iterating all vertices in open_mesh
        for (const auto& iVertex : open_mesh.vertices())
        {
            vertex[iVertex.idx()] = vector<double>{ open_mesh.point(iVertex)[0],open_mesh.point(iVertex)[1],open_mesh.point(iVertex)[2] };
        }

        vector<vector<int>> faces;
        faces.resize(open_mesh.n_faces());
        for (const auto& iFace : open_mesh.faces())
        {
            for (const auto& iFaceVertex : open_mesh.fv_ccw_range(iFace))
            {
                faces[iFace.idx()].push_back(iFaceVertex.idx());
            }
        }

        vector<vector<double>> vertex_texture;
        vector<vector<int>> faces_texture(faces.size());
        poly_mesh.readOBJModel(vertex, vertex_texture, faces, faces_texture, false);

    }

}

///==============================================================================//
///                         OpenMesh Get Operation
///==============================================================================//

void GetFaceVerList(OpenPolyMesh * polyMesh, OpenPolyMesh::FaceIter fh, vector<Vector3d> & verList)
{
    OpenPolyMesh::FaceVertexIter fv_it_poly;

    for (fv_it_poly=polyMesh->fv_iter( *fh ); fv_it_poly.is_valid(); ++fv_it_poly)
    {
        Vector3d currVer;
        currVer[0] = polyMesh->point(*fv_it_poly)[0];
        currVer[1] = polyMesh->point(*fv_it_poly)[1];
        currVer[2] = polyMesh->point(*fv_it_poly)[2];

        verList.push_back(currVer);
    }
}




///==============================================================================//
///                             Least Squares Method
///==============================================================================//

void FindFittedPlane_LSM(MatrixXd points, Vector3d & normal, double & d)
{
    // 1. compute centroid
    Eigen::RowVector3d centroid = points.colwise().mean();

    //2. delete centroid
    Eigen::MatrixXd demean = points;
    demean.rowwise() -= centroid;

    //3. SVD decomposition to solve eigen vector 
    Eigen::JacobiSVD<Eigen::MatrixXd> svd(demean, Eigen::ComputeThinU | Eigen::ComputeThinV);
    Eigen::Matrix3d V = svd.matrixV();

    // 5. plane normal a,b,c
    Eigen::RowVector3d rowNormal;
    rowNormal << V(0,2), V(1,2), V(2,2);
    normal(0) = rowNormal(0); normal(1) = rowNormal(1); normal(2) = rowNormal(2);

    // 6. origin to plane distance d
    d = -rowNormal * centroid.transpose();
}

void FindFittedPlane_LSM(vector<Vector3d> verList, Vector3d & normal)
{
    MatrixXd points;
    points.resize(verList.size(), 3);

    for (int j = 0; j < verList.size(); ++j)
    {
        points(j, 0) = verList[j][0];
        points(j, 1) = verList[j][1];
        points(j, 2) = verList[j][2];
    }

    // 1. compute centroid
    Eigen::RowVector3d centroid = points.colwise().mean();

    //2. delete centroid
    Eigen::MatrixXd demean = points;
    demean.rowwise() -= centroid;

    //3. SVD decomposition to solve eigen vector 
    Eigen::JacobiSVD<Eigen::MatrixXd> svd(demean, Eigen::ComputeThinU | Eigen::ComputeThinV);
    Eigen::Matrix3d V = svd.matrixV();

    // 5. plane normal a,b,c
    Eigen::RowVector3d rowNormal;
    rowNormal << V(0,2), V(1,2), V(2,2);
    normal(0) = rowNormal(0); normal(1) = rowNormal(1); normal(2) = rowNormal(2);
}




///==============================================================================//
///                             Add Property to OpenPolyMesh
///==============================================================================//

void AddVertexTextureCoord2PolyMesh(OpenPolyMesh & polyMesh)
{
    polyMesh.request_vertex_texcoords2D();

    OpenPolyMesh triMesh = polyMesh;
    triMesh.triangulate();

    MatrixXd V_uv;

    MatrixXd V;
    MatrixXi F;
    PolyMesh2Matrix(triMesh, V, F);

    Vector3d minPoint = V.colwise().minCoeff();
    Vector3d maxPoint = V.colwise().maxCoeff();

    for (OpenPolyMesh::VertexIter v_it=polyMesh.vertices_begin(); v_it!=polyMesh.vertices_end(); ++v_it)
    {
        float x, y, z, r;
        float theta, phi;

        x = polyMesh.point(*v_it)[0];
        y = polyMesh.point(*v_it)[1];
        z = polyMesh.point(*v_it)[2];

        r = sqrt(x*x+y*y);
        theta = atan2(y,x) + 3.1415926;
        phi = atan2(r,z);

        double t0 = theta/(2*3.1415926);
        double t1 = phi/3.1415926;

        polyMesh.set_texcoord2D(*v_it, OpenPolyMesh::TexCoord2D(t0, t1));
    }
}




///==============================================================================//
///                             Random Stuff
///==============================================================================//

vector<int> GetRandomObjIndexList(vector<float> possibList, float alpha, int objNum)
{
    vector<int> objIndexList;
    if ( objNum > possibList.size() || objNum <= 0 )
    {
        printf("Warning: The input objNum is not correct %d ! \n\n", objNum);
        return objIndexList;
    }

    while( objIndexList.size() < objNum )
    {
        int tempIndex = GetRandomObjIndex(possibList, alpha);
        if ( std::find(objIndexList.begin(), objIndexList.end(), tempIndex) == objIndexList.end() )
        {
            objIndexList.push_back(tempIndex);
        }
    }

    return objIndexList;
}


// Input:  the selection possibility value of each object
// Output: randomly selected object index
int GetRandomObjIndex(vector<float> possibList, float alpha)
{
    if ( possibList.size() == 0)
        return -1;

    if ( possibList.size() == 1)
        return 0;

    vector<float> possibMapList = PossibExpMapping(possibList, alpha);

    // Compute possibility regions for objects with possibility value [P0, P1, P2, ..., P(k-1), Pk]
    // which is [P0, P0+P1, P0+P1+P2, ..., P0+P1+..+P(k-1), P0+P1+..+P(k-1)+Pk]
    vector<float> possibRegions;
    for (int i=0; i<possibMapList.size(); i++)
    {
        float possibSum = 0;
        for (int j=0; j<=i; j++)
        {
            possibSum += possibMapList[j];
        }
        possibRegions.push_back(possibSum);
    }

    // Generate a random value in range [0, P0+P1+..+P(k-1)+Pk)
    int lastObjIndex = possibMapList.size() - 1;
    float randValue = (rand()/(RAND_MAX+1.0)) * possibRegions[lastObjIndex];

    // Return object index by finding which region the random value falls into
    for (int i=0; i<possibRegions.size(); i++)
    {
        // Find each object's possibility range
        float regionMinValue, regionMaxValue;
        if ( i == 0 )
        {
            regionMinValue = 0;
            regionMaxValue = possibRegions[0];
        }
        else
        {
            regionMinValue = possibRegions[i-1];
            regionMaxValue = possibRegions[i];
        }

        // Return the randomly selected object index
        if ( randValue >= regionMinValue &&
             randValue <= regionMaxValue )
        {
            return i;
        }
    }

    printf("Warning: the return random value may not be correct. \n");

    return 0;
}


vector<float> PossibExpMapping(vector<float> possibList, float alpha)
{
    // Check if the input possibility values are correct
    for (int i=0; i<possibList.size(); i++)
    {
        if ( possibList[i] < 0 || possibList[i] > MAX_INT )
        {
            printf("Warning: The input possibility values [i=%2d  P=%.2f] are not correct! \n\n", i, possibList[i]);
        }
    }

    // Possibility value exponential mapping
    vector<float> possibMapList;
    for (int i=0; i<possibList.size(); i++)
    {
        float tempPossib = pow(possibList[i], alpha);
        possibMapList.push_back(tempPossib);
        //printf("i=%d  P1 %.2f  P2 %.2f \n", i, possibList[i], possibMapList[i]);
    }

    // Calculate the sum of all the possibility values in each list
    //float totalPossib1 = 0;
    //float totalPossib2 = 0;
    //for (int i=0; i<possibList.size(); i++)
    //{
    //	totalPossib1 += possibList[i];
    //	totalPossib2 += possibMapList[i];
    //}
    ////printf("Total Possib 1: %.2f \n", totalPossib1);
    ////printf("Total Possib 2: %.2f \n", totalPossib2);

    //// Normalize the possibility values in each list
    //for (int i=0; i<possibList.size(); i++)
    //{
    //	possibList[i]    /= totalPossib1;
    //	possibMapList[i] /= totalPossib2;
    //	//printf("i=%d  P1 %.2f  P2 %.2f \n", i, possibList[i], possibMapList[i]);
    //}

    return possibMapList;
}


// Return a float value in [0 1)
float GetRandomNumber(int seedIndex)
{
    if ( seedIndex < 1 )
        printf("Warning: seedIndex cannot be smaller than 1! \n\n");

    float randValue = seedIndex * rand()/(RAND_MAX+1.0);

    if( randValue > 1.0 )
        randValue = randValue - floor(randValue);
    else if( randValue == 1.0 )
        randValue = 0.999999;

    return randValue;
}