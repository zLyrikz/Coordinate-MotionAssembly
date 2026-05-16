#include "ContactFragileTest.h"
#include <CGAL/Surface_mesh.h>
#include <CGAL/Simple_cartesian.h>
#include <CGAL/squared_distance_3.h>
#include <cmath>
#include <Eigen/Geometry>

typedef CGAL::Simple_cartesian<double> Kernel;
typedef CGAL::Surface_mesh<Kernel::Point_3> SurfaceMesh;
typedef Kernel::Point_3 Point;
typedef Kernel::Triangle_3 Triangle;

ContactFragileTest::ContactFragileTest(const std::vector<std::vector<std::array<OpenMesh::Vec3f, 4>>> _part_contacts)
    : part_contacts_(_part_contacts) {
}

ContactFragileTest::~ContactFragileTest() {}


bool ContactFragileTest::Test(double _degree_threshold, double _distance_threshold)
{
    if (0)
    {
        return false;
    }

	bool fragile_found = false;
    bool check_all_faces = false; // set true for debugging purpose
	fragile_edges_.resize(part_contacts_.size());
	fragile_points_.resize(part_contacts_.size());
	int count_part = 0;
    for (const auto& sequence : part_contacts_)
    {
        size_t n = sequence.size();
        if (n < 3) continue;

        for (size_t i = 0; i < n; ++i)
        {
            size_t next = (i + 1) % n;



			// ----------------------------------------------------
			// --- Dihedral Angle Test ---
			// ----------------------------------------------------

            // Calculate Normals (assuming CCW ordering from outside)
            Eigen::Vector3d n1 = quad_normal(sequence[i]);
            Eigen::Vector3d n2 = quad_normal(sequence[next]);
			double angle_n_rad = std::acos(std::clamp(n1.dot(n2), -1.0, 1.0));
			double dihedral_angle_rad = M_PI - angle_n_rad;

			// decide take the greater side of the dihedral angle (2*pi - dihedral_angle)
			// by checking the direction of the cross product with respect to
            // shared edge: note this requires input is consistent with what we intended here 
            auto shared_v_down = sequence[i][1];
            auto shared_v_up = sequence[i][2];
            Eigen::Vector3d shared_edge_downward_direction = Eigen::Vector3d(shared_v_down[0], shared_v_down[1], shared_v_down[2]) -
				Eigen::Vector3d(shared_v_up[0], shared_v_up[1], shared_v_up[2]); 
            Eigen::Vector3d cross_n = n1.cross(n2);
			bool is_greater_side = (cross_n.dot(shared_edge_downward_direction) > 0);

            if (is_greater_side) 
            {
				dihedral_angle_rad = 2 * M_PI - dihedral_angle_rad;
            }

			double dihedral_angle = dihedral_angle_rad * 180.0 / M_PI;

            if (dihedral_angle < _degree_threshold)
            {
                fragile_found = true;

                if (!check_all_faces)
                {
                    return true;
                }
				// else continue to check all faces for debugging

                fragile_edges_[count_part].push_back({
                    Eigen::Vector3d(sequence[i][1][0], sequence[i][1][1], sequence[i][1][2]),
                    Eigen::Vector3d(sequence[i][2][0], sequence[i][2][1],  sequence[i][2][2])
					});

            }
			// ----------------------------------------------------
            // --- Proximity Test ---
			// ----------------------------------------------------
            for (size_t j = 0; j < n; ++j)
            {
				// skip self and neighbors
                if (j == i || j == (i + 1) % n || j == (i + n - 1) % n) continue;


                int close_points_count0 = 0;
                std::vector<int> edge0_p_id{ 1,2 };
                for (int p = 0; p < edge0_p_id.size(); ++p)
                {
                    Eigen::RowVector3d point(sequence[i][edge0_p_id[p]][0], sequence[i][edge0_p_id[p]][1], sequence[i][edge0_p_id[p]][2]);
                    if (point_to_quad_distance(point, sequence[j]) < _distance_threshold)
                        close_points_count0++;
                }
				if (close_points_count0 == 2)
                {
					fragile_found = true;
					if (!check_all_faces)
                        return true;

					fragile_points_[count_part].push_back({
                        get_center(sequence[i]),
                        get_center(sequence[j])
                    });
                }

                int close_points_count1 = 0;
                std::vector<int> edge1_p_id{ 0,3 };
                for (int p = 0; p < edge1_p_id.size(); ++p)
                {
                    Eigen::RowVector3d point(sequence[j][edge1_p_id[p]][0], sequence[j][edge1_p_id[p]][1], sequence[j][edge1_p_id[p]][2]);
                    if (point_to_quad_distance(point, sequence[i]) < _distance_threshold)
                        close_points_count1++;
                }
                if (close_points_count1 == 2)
                {
                    fragile_found = true;
                    if (!check_all_faces)
                        return true;

                    fragile_points_[count_part].push_back({
                        get_center(sequence[i]),
                        get_center(sequence[j])
                        });
                }
            }
        }

		count_part++;
    }
    return fragile_found;
}


// --- Helper: compute distance from point to quad (split into two triangles) ---
double ContactFragileTest::point_to_quad_distance(const Eigen::RowVector3d& P,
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
Eigen::Vector3d ContactFragileTest::quad_normal(const std::array<OpenMesh::Vec3f, 4>& quad)
{
    Eigen::Vector3d A(quad[0][0], quad[0][1], quad[0][2]);
    Eigen::Vector3d B(quad[1][0], quad[1][1], quad[1][2]);
    Eigen::Vector3d C(quad[2][0], quad[2][1], quad[2][2]);

    Eigen::Vector3d n = (B - A).cross(C - B);
    return n.normalized();
}

// Helper to get quad center
Eigen::Vector3d ContactFragileTest::get_center(const std::array<OpenMesh::Vec3f, 4>& quad) {
    Eigen::Vector3d c(0, 0, 0);
    for (int i = 0; i < 4; ++i) c += Eigen::Vector3d(quad[i][0], quad[i][1], quad[i][2]);
    return c / 4.0;
}
