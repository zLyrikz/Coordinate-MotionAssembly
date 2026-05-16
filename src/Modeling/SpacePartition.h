#pragma once
#include "Render/RenderElements.h"
#include <OpenMesh/Core/Mesh/PolyMesh_ArrayKernelT.hh>
#include <Eigen/Core>

typedef OpenMesh::PolyMesh_ArrayKernelT<>  OpenPolyMesh;
using std::vector;

class SpacePartition
{
public:
	SpacePartition(const OpenPolyMesh& _mesh, int _part_num, const std::vector<Eigen::Vector3d>& _part_velocity);
	~SpacePartition();

	void ComputePartitioning_DefaultNormal( const Eigen::Vector3d& _plane_center = Eigen::Vector3d::Zero(), bool _accurate = false, RenderElements* _render = nullptr);// TODO allow plane normal to tilt

	void GetFacesInSpaceIDs(vector<vector<int>>& _face_in_space_ids) const { _face_in_space_ids = face_in_space_ids_; }

private:

	void ComputeRelativeVelocity();

	// determine which space the vertex belongs to
	// vertex belong to part i, if for all j != i, the vertex is in the half space defined by the plane with normal normal[i][j] and passing through _plane_center
	vector<int> VertexInWhichSpace(const Eigen::Vector3d& vertex_pos, const Eigen::Vector3d& _plane_center, bool _accurate = false) const;

private:
	// input
	OpenPolyMesh* mesh_;
	int part_num_;
	const std::vector<Eigen::Vector3d>* part_velocity_;// velocity of each part, size = part_num_



	// utility info
	std::vector<std::vector<Eigen::Vector3d>> relative_velocity_;// relative velocity of all pair of parts, size = part_num_ * part_num_;relative_velocity_[i][j] pointing from i to j
	std::vector<std::vector<Eigen::Vector3d>> normal_;// the plane normal that separates the parts, size = part_num_ * part_num_, normal[i][j] is the normal of the plane that separates part i and part j, pointing from i to j

	// results
	vector<int> vertex_in_space_ids_; // each element is a vertex's belonged space id
	vector<vector<int>> face_in_space_ids_; // each element is a face's belonged space id (remove same vertex space ids )
};

