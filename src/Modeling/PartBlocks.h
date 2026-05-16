#pragma once
#include <vector>
//#include <Eigen/Core>
#include <OpenMesh/Core/Mesh/PolyMesh_ArrayKernelT.hh>
typedef OpenMesh::PolyMesh_ArrayKernelT<>  OpenPolyMesh;

class PartBlocks
{
public:
	struct VertexInfo {
		bool is_boundary_;

		// when vertex is on boundary(is_boundary_==true), record the two adjacent boundary edges in base_mesh
		// halfedge_ in this part
		OpenMesh::HalfedgeHandle halfedge0_;
		OpenMesh::HalfedgeHandle halfedge1_;

		//// when vertex is on boundary(is_boundary_==true), record the two adjacent edges in base_mesh
		//OpenMesh::EdgeHandle edge0_;
		//OpenMesh::EdgeHandle edge1_;

		//// the face_i of this part that contains edge_i
		//OpenMesh::FaceHandle face0_;
		//OpenMesh::FaceHandle face1_;

	};

	struct BoundaryEdge {
		// local index of the vertex in blocks_top_vertices_
		int vertex_local_from_;
		int vertex_local_to_;

		// the edge in base mesh
		OpenMesh::HalfedgeHandle halfedge_;
	};

public:
	PartBlocks();
	~PartBlocks();

	void SetPartID(int _part_id) { part_id_ = _part_id; }
	void SetBlocksTop(const std::vector<OpenMesh::FaceHandle>& _blocks_top) { blocks_top_ = _blocks_top; }
	void SetBlocksTopVertex(const std::vector<OpenMesh::VertexHandle>& _blocks_top_vertices) { blocks_top_vertices_ = _blocks_top_vertices; }
	void SetFacesLocalIndex(const std::vector<std::vector<int>>& _faces) { faces_local_ = _faces; }
	void SetGlobal2LocalVertexID(const std::unordered_map<int, int>& _global2local_vertex_id) { global2local_vertex_id_ = _global2local_vertex_id; }
	void SetBlocksTopVerticesInfo(const std::vector<VertexInfo>& _blocks_top_vertices_info) { blocks_top_vertices_info_ = _blocks_top_vertices_info; }
	void SetPartShellMesh(const OpenPolyMesh& _shell) { shell_ = _shell; }

	// can compute after SetBlocksTopVerticesInfo
	void ComputeBoundaryEdges(const OpenPolyMesh& _base_mesh);
	const std::vector<BoundaryEdge>* GetBoundaryEdges() const { return &boundary_edges_; }
	// can compute after ComputeBoundaryEdges
	void ComputeHalfedge2BoundaryMap();
	const std::unordered_map<int, int>* GetHalfedge2BoundaryMap() const { return &halfedge2boundary_map_; }

	const std::vector<OpenMesh::FaceHandle>* GetBlocksTop() const { return &blocks_top_; }
	const std::vector<OpenMesh::VertexHandle>* GetBlocksTopVertex() const { return &blocks_top_vertices_; }
	const std::vector<std::vector<int>>* GetFacesLocalIndex() const { return &faces_local_; }
	const std::vector<VertexInfo>* GetBlocksTopVerticesInfo() const { return &blocks_top_vertices_info_; }
	int GetGlobal2LocalVertexID(int _global_vertex_id) const;

	const OpenPolyMesh* GetPartShellMesh() const { return &shell_; }
	//// this mesh model is simply the offset blocks, so the contact faces between the blocks are included
	//void ComputeShell(double _offset_distance);
	//void GetShellMesh(OpenPolyMesh& _shell) const { _shell = shell_; }

private:
	int part_id_;
	std::vector<OpenMesh::FaceHandle> blocks_top_;// faces in base_mesh
	std::vector<OpenMesh::VertexHandle> blocks_top_vertices_;// vertices in base mesh
	std::vector<VertexInfo> blocks_top_vertices_info_;//size = blocks_top_vertices_; info of the vertices in base mesh
	
	std::unordered_map<int, int> global2local_vertex_id_;// global vertex id -> local vertex id
	std::vector<std::vector<int>> faces_local_;// local vertex index, i.e. vertex index is for blocks_top_vertices_; size = blocks_top_
	std::vector<BoundaryEdge> boundary_edges_; // the edges at the boundary of the part shell top surface
	std::unordered_map<int, int> halfedge2boundary_map_; // halfedge_id -> index of the boundary_edges_
	//std::vector<std::pair<int, std::vector<OpenMesh::EdgeHandle>>> neighbors_; // <neighbor part id, contact edges with the neighbor part>
	OpenPolyMesh shell_;

};

