#pragma once
#include <vector>
#include <array>
#include <Eigen/Core>
#include <OpenMesh/Core/Mesh/PolyMesh_ArrayKernelT.hh>

#include <CGAL/Surface_mesh.h>
#include <CGAL/Simple_cartesian.h>
#include <CGAL/Side_of_triangle_mesh.h>
#include <CGAL/AABB_tree.h>
#include <CGAL/AABB_traits.h>
#include <CGAL/AABB_face_graph_triangle_primitive.h>
typedef CGAL::Simple_cartesian<double> Kernel;
typedef CGAL::Surface_mesh<Kernel::Point_3> SurfaceMesh;
typedef CGAL::Side_of_triangle_mesh<SurfaceMesh, Kernel> PointInside;
typedef CGAL::AABB_face_graph_triangle_primitive<SurfaceMesh> Primitive;
typedef CGAL::AABB_tree<CGAL::AABB_traits<Kernel, Primitive>> Tree;
typedef OpenMesh::PolyMesh_ArrayKernelT<>  OpenPolyMesh;


class FragileTest
{
public:
	FragileTest(const Eigen::MatrixXd& _vertices, const Eigen::MatrixXi& _faces );// mesh input
	~FragileTest();

	//void Initialize();

	// sample points on the mesh 
	// test 1. whether the point is closer to any quad than distance threshold
	// test 2. if 1. is true, whether the face normal that the point is on and the quad normal have an angle smaller than degree_threshold(parallel enough)
	// 
	// 
	// input:
	// degree_threshold: in degrees, not radians
	//
	// output:
	// return true if fragile (i.e., both test 1. and test 2. are satisfied for any sampled point)
	// return false if not fragile
	bool Test(const std::vector<std::array<OpenMesh::Vec3f, 4>>& _quads, double _degree_threshold, double _distance_threshold, int _num_point_sample, bool _is_test_all_points = false);

public:
	//for debug
	std::vector<Eigen::Vector3d> fragile_points_;

private:
	// --- Helper functions inside the class --- 
	static double point_to_quad_distance(const Eigen::RowVector3d& P,
		const std::array<OpenMesh::Vec3f, 4>& quad);
	static Eigen::Vector3d quad_normal(const std::array<OpenMesh::Vec3f, 4>& quad);
	// Check if point lies inside triangle (using barycentric coordinates) 
	static bool point_in_triangle(const Eigen::Vector3d& P, const Eigen::Vector3d& A, const Eigen::Vector3d& B, const Eigen::Vector3d& C);
	// Project point onto quad plane and check if inside 
	static bool point_in_quad_projection(const Eigen::RowVector3d& P, const std::array<OpenMesh::Vec3f, 4>& quad, Eigen::Vector3d& _projected);

private:
	Eigen::MatrixXd vertices_;
	Eigen::MatrixXi faces_;
	//std::vector<std::array<OpenMesh::Vec3f, 4>> quads_;

	// for point inside test
	SurfaceMesh* mesh_;
	Tree* tree_;
	PointInside* inside_test_;
};

