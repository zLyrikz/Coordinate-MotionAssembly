#pragma once
#include "BaseSurface.h"
#include "PartBlocks.h"
#include "Render/RenderElements.h"
using std::vector;

// Coding reminder:
// when vertex move, update base mesh vertex and face normal
// when part topology change, update the topology info

class ShellAssembly
{
public:
	enum EdgeState { CONTACT_EDGE, WITHIN_PART, BASE_BOUNDARY };
	// in which one/two parts does the edge belong
	struct EdgeInfo {
		// CONTACT_EDGE  if edge belongs to two parts, and they are in contact
		// WITHIN_PART   if edge belongs to one part
		// BASE_BOUNDARY if edge belongs to one part, and it is at the boundary of the base mesh
		EdgeState state_;      
		int part1_id_;         // Part ID of one face adjacent to the edge
		int part2_id_;         // Part ID of the other face (if at boundary, set as -1)

		// halfedge_i in part_i
		OpenMesh::HalfedgeHandle halfedge1_; 
		OpenMesh::HalfedgeHandle halfedge2_;// invalid iff part2_id_==-1
	};

public:
	ShellAssembly(BaseSurface* _base_surface);
	ShellAssembly();
	~ShellAssembly();

	void Clear();
	void SetBaseSurface(BaseSurface* _base_surface) { base_surface_ = _base_surface; }
	void SetParts(const std::vector<std::vector<int>>& _parts_faces, RenderElements* _render = nullptr);

	// this construction is not based on offset every vertices
	// WARNING, it is not suitable for open base surface (because boundary edges are not arranged well on the plane)
	// this assumes parts are separated by planes that are all passing through _center
	// so parts are formed by base surface, and the side polygonal faces: base surface separating seams + lines from _center to the seam corners
	void ComputePartGeometry_Center(const Eigen::Vector3d& _center, bool _crop_collision, RenderElements& _render, bool _log_info = true);

	// note: // resolve possible collision by crop the intersection of two parts
	// before computing, update base surface: tilt angle, offset direction, face normal, and vertex normal 
	// crop collision is to crop the intersection of two parts, the intention is to avoid the collision at the junction point of several parts
	// if _offset_boundary_toward is given, then the boundary vertex offset direction is _offset_boundary_toward - vertex_position
	bool ComputePartGeometry(double _offset_distance, bool _crop_collision, RenderElements& _render, bool _log_info = true, int _offset_control = 0, Eigen::Vector3d* _offset_boundary_toward = nullptr);
	void GetPartGeometry(std::vector<OpenPolyMesh>& _part_geometry);

	void ComputePartTopSurface(std::vector<OpenPolyMesh>& _part_top_surfaces) const;
	// compute the contact edges between two parts, halfedge handle is in _part1
	void ComputeContactEdges(int _part1, int _part2, std::vector<OpenMesh::HalfedgeHandle>& _contact_edges) const;
	//void ComputeAllContactEdges(vector<pair<int,int>>& _contacts, std::vector<std::vector<OpenMesh::HalfedgeHandle>>& _contact_edges) const;

	const vector<EdgeInfo>* GetEdgeInfo() const { return &edge_info_; }
	const BaseSurface* GetBaseSurface() const { return base_surface_; }
	BaseSurface* GetBaseSurface_ToModify() { return base_surface_; }
	const std::vector<std::vector<int>>& GetPartsFaces() const { return parts_faces_; }
	double GetEdgeLength(int _edge_info_id) const;

private:
	void ComputeEdgeContactInfo(const std::vector<std::vector<int>>& _parts_faces);

	// vertex offset direction is the intersection of the two offset faces 
	bool ComputePartGeometry_Intersect(double _offset_distance, bool _crop_collision, RenderElements& _render);
	// when the intersection cannot be under both faces, do not offset
	bool ComputePartGeometry_Cut(double _offset_distance, bool _crop_collision, RenderElements& _render, bool _log_info = true, int _offset_control = 0, Eigen::Vector3d* _offset_boundary_toward = nullptr);

	// Function to compute intersection of two rays on the same plane
	bool intersectRays(const Eigen::Vector3d& p1, const Eigen::Vector3d& d1,
		const Eigen::Vector3d& p2, const Eigen::Vector3d& d2,
		Eigen::Vector3d& intersection, double& _t1, double& _t2) const;

private:
	BaseSurface* base_surface_;
	std::vector<std::vector<int>> parts_faces_;
	std::vector<int> face2part_map_;// face id to part id: face2part_map_[i] = part id of face i

	std::vector<PartBlocks> part_blocks_;
	vector<EdgeInfo> edge_info_;
	std::vector<std::vector<int>> parts_edges_;// store the edge ids of each part, the edge id is the index in base surface edges

// for debug
public:
	// input
	vector<Eigen::Vector3d> penrose_normal;// contact normal allowed, pointing from key_contact_pairs[0] to key_contact_pairs[1]
	vector<array<int, 2>> key_contact_pairs;
	vector<vector<OpenMesh::EdgeHandle>> key_edges;// outer vector is key contact pairs, inner vector(size=2) is edges of the contact pair
	// computed info for debug
	vector<vector<Eigen::Vector3d>> key_normals;
};
