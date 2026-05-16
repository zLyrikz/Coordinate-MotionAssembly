#include "FragileTest.h"
#include <igl/random_points_on_mesh.h>
#include <igl/per_face_normals.h>
#include <igl/winding_number.h>
#include <CGAL/squared_distance_3.h>


//#include <CGAL/Polygon_mesh_processing/IO/polygon_mesh_io.h>
#include <cmath>
#include <algorithm> // for std::clamp

typedef Kernel::Point_3 Point;
typedef Kernel::Triangle_3 Triangle;


FragileTest::FragileTest(const Eigen::MatrixXd& _vertices, const Eigen::MatrixXi& _faces)
{
	//mesh_ = nullptr;
	//tree_ = nullptr;
	//inside_test_ = nullptr;

    vertices_ = _vertices;
    faces_ = _faces;

    mesh_ = new SurfaceMesh();
    std::vector<SurfaceMesh::Vertex_index> v_indices;
    // 1. Add all unique vertices first
    for (int i = 0; i < _vertices.rows(); ++i) {
        v_indices.push_back(mesh_->add_vertex(Point(_vertices(i, 0), _vertices(i, 1), _vertices(i, 2))));
    }
    // 2. Add faces using those indices
    for (int i = 0; i < _faces.rows(); ++i) {
        mesh_->add_face(v_indices[_faces(i, 0)], v_indices[_faces(i, 1)], v_indices[_faces(i, 2)]);
    }

    tree_ = new Tree(faces(*mesh_).first, faces(*mesh_).second, *mesh_);
    inside_test_ = new PointInside(*tree_);

    // CRITICAL: AABB tree must be built or accelerated
    tree_->accelerate_distance_queries();
}
FragileTest::~FragileTest() 
{
	if (mesh_ != nullptr)
		delete mesh_;
	if (tree_ != nullptr)
		delete tree_;
    if (inside_test_ != nullptr)
		delete inside_test_;
}

// --- Helper: compute distance from point to quad (split into two triangles) ---
double FragileTest::point_to_quad_distance(const Eigen::RowVector3d& P,
    const std::array<OpenMesh::Vec3f, 4>& quad)
{
    Point p(P[0], P[1], P[2]);

    Point A(quad[0][0], quad[0][1], quad[0][2]);
    Point B(quad[1][0], quad[1][1], quad[1][2]);
    Point C(quad[2][0], quad[2][1], quad[2][2]);
    Point D(quad[3][0], quad[3][1], quad[3][2]);

    Triangle t1(A, B, C);
    Triangle t2(A, C, D);

    double d1 = CGAL::squared_distance(p, t1);
    double d2 = CGAL::squared_distance(p, t2);

    return std::sqrt(std::min(d1, d2));
}

// --- Helper: compute normal of quad ---
Eigen::Vector3d FragileTest::quad_normal(const std::array<OpenMesh::Vec3f, 4>& quad)
{
    Eigen::Vector3d A(quad[0][0], quad[0][1], quad[0][2]);
    Eigen::Vector3d B(quad[1][0], quad[1][1], quad[1][2]);
    Eigen::Vector3d C(quad[2][0], quad[2][1], quad[2][2]);

    Eigen::Vector3d n = (B - A).cross(C - A);
    return n.normalized();
}

// --- Main test function ---
bool FragileTest::Test(const std::vector<std::array<OpenMesh::Vec3f, 4>>& _quads, 
    double degree_threshold,
    double distance_threshold,
    int num_point_sample, bool _is_test_all_points)
{
    if (0)
    {
        return false;
    }

    //distance_threshold *= 0.3;

	std::cout << "Start Fragile Test: degree_threshold = " << degree_threshold
         << ", distance_threshold = " << distance_threshold
         << ", num_point_sample = " << num_point_sample << std::endl;

	std::cout << "Number of quads: " << _quads.size() << std::endl;

    // Sample points on mesh using libigl overload
    Eigen::MatrixXd B;   // barycentric coords
    Eigen::VectorXi FI;  // face indices
    Eigen::MatrixXd X;   // positions
    igl::random_points_on_mesh(num_point_sample, vertices_, faces_, B, FI, X);

    // Compute per-face normals
    Eigen::MatrixXd FN;
    igl::per_face_normals(vertices_, faces_, FN);

    bool is_test_all_points = _is_test_all_points;//set to true if used for debug
	bool is_fragile = false;
    for (int i = 0; i < num_point_sample; ++i)
    {
        const Eigen::RowVector3d P = X.row(i);
        const int fIdx = FI(i);
        const Eigen::Vector3d faceNormal = FN.row(fIdx).normalized();

        for (const auto& quad : _quads)
        {
            double dist = point_to_quad_distance(P, quad);
			//std::cout << "Point " << i << ": distance to quad = " << dist << std::endl;
            Eigen::Vector3d projected;
            if (!point_in_quad_projection(P, quad, projected)) continue; // skip if projection outside quad

   //         double wn = igl::winding_number(vertices_, faces_, projected);
			//if (wn < 0.5) continue; // skip if point outside mesh

            Point p_proj(projected[0], projected[1], projected[2]);
            if ((*inside_test_)(p_proj) != CGAL::ON_BOUNDED_SIDE)
                continue; // skip if outside mesh


            if (dist < distance_threshold)
            {
                Eigen::Vector3d qn = quad_normal(quad);
                double cosang = std::clamp(faceNormal.dot(qn), -1.0, 1.0);
                double angle_deg = std::acos(cosang) * 180.0 / M_PI;

     //           std::cout << "Point " << i << ": distance to quad = " << dist
					//<< ", angle = " << angle_deg << std::endl;
     //           fragile_points_.push_back(P.transpose());

                if (angle_deg < degree_threshold)
                {
      //              std::cout << "Fragile point found at index " << i << ": distance = "
						//<< dist << ", angle = " << angle_deg << std::endl;
                    if (is_test_all_points)
                    {
						is_fragile = true;
						fragile_points_.push_back(P.transpose());
					}
                    else
                    {
                        is_fragile = true;
                        return true; // Found a point satisfying both tests
                    }
                }
            }
        }
    }
    return is_fragile;
}

// Check if point lies inside triangle (using barycentric coordinates)
bool FragileTest::point_in_triangle(const Eigen::Vector3d& P,
    const Eigen::Vector3d& A,
    const Eigen::Vector3d& B,
    const Eigen::Vector3d& C)
{
    Eigen::Vector3d v0 = C - A;
    Eigen::Vector3d v1 = B - A;
    Eigen::Vector3d v2 = P - A;

    double dot00 = v0.dot(v0);
    double dot01 = v0.dot(v1);
    double dot02 = v0.dot(v2);
    double dot11 = v1.dot(v1);
    double dot12 = v1.dot(v2);

    double invDenom = 1.0 / (dot00 * dot11 - dot01 * dot01);
    double u = (dot11 * dot02 - dot01 * dot12) * invDenom;
    double v = (dot00 * dot12 - dot01 * dot02) * invDenom;

    return (u >= 0) && (v >= 0) && (u + v <= 1);
}

// Project point onto quad plane and check if inside
bool FragileTest::point_in_quad_projection(const Eigen::RowVector3d& P,
    const std::array<OpenMesh::Vec3f, 4>& quad, Eigen::Vector3d& _projected)
{
    Eigen::Vector3d A(quad[0][0], quad[0][1], quad[0][2]);
    Eigen::Vector3d B(quad[1][0], quad[1][1], quad[1][2]);
    Eigen::Vector3d C(quad[2][0], quad[2][1], quad[2][2]);
    Eigen::Vector3d D(quad[3][0], quad[3][1], quad[3][2]);

    Eigen::Vector3d n = (B - A).cross(C - A).normalized();
    _projected = P.transpose() - ((P.transpose() - A).dot(n)) * n;

    // inside either triangle
    return point_in_triangle(_projected, A, B, C) || point_in_triangle(_projected, A, C, D);
}
