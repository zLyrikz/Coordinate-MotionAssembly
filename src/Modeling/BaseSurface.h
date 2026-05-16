#pragma once
#include "Render/RenderElements.h"

#include <vector>
#include <Eigen/Core>
#include <OpenMesh/Core/Mesh/PolyMesh_ArrayKernelT.hh>
typedef OpenMesh::PolyMesh_ArrayKernelT<>  OpenPolyMesh;

// shell top surface (polygonal mesh), will offset to get the shell (offset direction acute to negative normal direction)
// can be closed or open
// parts are formed by clustering polygons
class BaseSurface
{
public:
	BaseSurface();
	// notice the base surface normal direction is important
	BaseSurface(const OpenPolyMesh& _base_mesh);
	//// copy constructor & assignment operator
	//BaseSurface(const BaseSurface& _base_surface);
	//BaseSurface& operator=(const BaseSurface& _base_surface);
	// Compare two BaseSurface objects for equality
	//bool operator==(const BaseSurface& other) const;
	~BaseSurface();

	void SetTiltAngle_UpdateOffsetDirection(const std::vector<double>& _tilt_angle);
	
	void UpdateDefaultOffsetDirections();
	void GetDefaultOffsetDirections(std::vector<Eigen::Vector3d>& _default_offset_directions) const { _default_offset_directions = default_offset_directions_; }
	void SetOffsetDirections(const std::vector<Eigen::Vector3d>& _offset_directions) {	offset_directions_ = _offset_directions;}

	// utility function
	// 
	// line direction is not considered 
	void TwoEdgeOffsetIntersectionLine(OpenMesh::Vec3d& _intersection_line, 
		const OpenMesh::HalfedgeHandle& _hafledge0, const OpenMesh::HalfedgeHandle& _hafledge1, RenderElements* _render = nullptr, bool _debug = false);
	void CopmuteOffsetDirection(std::vector<Eigen::Vector3d>& _offset_directions) const;// tilted from the default offset direction

	const OpenPolyMesh* GetBaseSurface() const { return &base_surface_; }
	OpenPolyMesh* GetBaseSurface_ToModify() { return &base_surface_; }
	const std::vector<Eigen::Vector3d>* GetOffsetDirections() const { return &offset_directions_; }

	// this mesh model is simply the offset blocks, so the contact faces between the blocks are included
	void ComputeShellBlocks(double _offset_distance, bool _compute_offset_direction = true);
	void GetShellBlocks(std::vector<OpenPolyMesh>& _shell_blocks) const { _shell_blocks = shell_blocks_; }
	void ComputeShell(double _offset_distance, bool _compute_offset_direction = true);// simply the union of blocks, duplicated faces between blocks exist
	void GetShellMesh(OpenPolyMesh& _shell) const { _shell = shell_; }

private:

	OpenPolyMesh base_surface_;

	// size = base surface edge number; offset direction for each edge; bisector of the dihedral angle of the two adjacent faces
	// remember to update this when base surface is updated
	std::vector<Eigen::Vector3d> default_offset_directions_;
	std::vector<double> tilt_angle_;// tilt the default offset direction to get offset direction; size = base surface edge number; edge direction is base_surface_.halfedge_handle(*e_it, 0);
	std::vector<array<double, 2>> tilt_angle_limit_;// the feasible interval of tilt angle, size = base surface edge number; the offset plane should not flip outward the base surface
	std::vector<Eigen::Vector3d> offset_directions_;// computed from default offset direction and tilt angle

	std::vector<OpenPolyMesh> shell_blocks_;// the blocks of the shell, each block is a polygonal mesh
	OpenPolyMesh shell_;

};

