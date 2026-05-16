#pragma once
#include <vector>
#include <array>
#include <Eigen/Core>
#include <OpenMesh/Core/Mesh/PolyMesh_ArrayKernelT.hh>
typedef OpenMesh::PolyMesh_ArrayKernelT<>  OpenPolyMesh;



class ContactFragileTest
{
public:
	ContactFragileTest(const std::vector<std::vector<std::array<OpenMesh::Vec3f, 4>>>  _part_contacts);
	~ContactFragileTest();
	
	// output:
	// return true if fragile (i.e., both test 1. and test 2. are satisfied for any sampled point)
	// return false if not fragile
	bool Test(double _degree_threshold, double _distance_threshold);

public:
	std::vector<std::vector<std::array<Eigen::Vector3d, 2>>> fragile_edges_;// dihedral angle test failed, add the shared edge
	std::vector<std::vector<std::array<Eigen::Vector3d, 2>>> fragile_points_;// point to quad center connections

private:
	// --- Helper functions inside the class --- 
	static double point_to_quad_distance(const Eigen::RowVector3d& P,
		const std::array<OpenMesh::Vec3f, 4>& quad);
	static Eigen::Vector3d quad_normal(const std::array<OpenMesh::Vec3f, 4>& quad);
	Eigen::Vector3d get_center(const std::array<OpenMesh::Vec3f, 4>& quad);
private:
	std::vector<std::vector<std::array<OpenMesh::Vec3f, 4>>> part_contacts_;
};

