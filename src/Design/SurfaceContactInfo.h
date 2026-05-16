#pragma once
#include "FaceCluster.h"
#include "Render/RenderElements.h"
#include <vector>
#include <Eigen/Core>
#include <unordered_set>
#include <unordered_map>
#include <OpenMesh/Core/Mesh/PolyMesh_ArrayKernelT.hh>
typedef OpenMesh::PolyMesh_ArrayKernelT<>  OpenPolyMesh;
using std::vector;

// the topological info of contact after faces clusters of the base surface mesh
class SurfaceContactInfo
{
public:
	struct ContactInfo
	{
		// two parts in contact
		// part_id2 > part_id1
		int part_id1;
		int part_id2;

		vector<OpenMesh::HalfedgeHandle> contact_edges; // the edges that are in contact between the two parts; in order
		//vector<OpenMesh::VertexHandle> contact_vertices; // the vertices that are in contact; same order with contact_edges

		// k-ring neighbor infos around contact_vertices
		vector<vector<OpenMesh::VertexHandle>> k_ring_vertices_part1;
		vector<vector<OpenMesh::EdgeHandle>> k_ring_edges_part1;
		vector<vector<OpenMesh::FaceHandle>> k_ring_faces_part1; 
		vector<vector<OpenMesh::VertexHandle>> k_ring_vertices_part2;
		vector<vector<OpenMesh::EdgeHandle>> k_ring_edges_part2;
		vector<vector<OpenMesh::FaceHandle>> k_ring_faces_part2; 

		// simply combining the part 1 and part 2 k-ring neighbors
		vector<vector<OpenMesh::VertexHandle>> k_ring_vertices;
		vector<vector<OpenMesh::EdgeHandle>> k_ring_edges;
		vector<vector<OpenMesh::FaceHandle>> k_ring_faces; // the faces that are in contact; same order with contact_edges

		void Clear()
		{
			part_id1 = -1;
			part_id2 = -1;
			contact_edges.clear();
			//contact_vertices.clear();
			k_ring_vertices_part1.clear();
			k_ring_edges_part1.clear();
			k_ring_faces_part1.clear();
			k_ring_vertices_part2.clear();
			k_ring_edges_part2.clear();
			k_ring_faces_part2.clear();
			k_ring_vertices.clear();
			k_ring_edges.clear();
			k_ring_faces.clear();
		}
	};

public:
	// input face cluster must have only certain faces (space_ids_ size == 1) and one connected face group (face_ids_ size == 1)
	SurfaceContactInfo(const OpenPolyMesh& _base_mesh, const vector<FaceCluster::ClusterInfo>& _face_cluster);
	~SurfaceContactInfo() = default;

	// return false if no contact between the two parts
	bool FindPairContactInfo(int _k_ring, int _part_id1, int _part_id2, ContactInfo& _out, RenderElements* _render = nullptr, bool _debug = false);

	void FindAllContactEdges(RenderElements* _render = nullptr, bool _debug = false);
	void FindAllContactInfo(int _k_ring, RenderElements* _render = nullptr, bool _debug = false);
	const vector<ContactInfo>* GetContactInfos() const { return &contact_infos_; }

	// return false if no contact between the two parts
	bool ComputeContactEdges(int _smaller_part_id, int _larger_part_id, ContactInfo& _out) const;// mostly copied from FindAllContactInfo 1.
	void ComputeKRingNeighbors_NotDifferentiateParts(int _k_ring, ContactInfo& _contact_info) const;
	void ComputeKRingNeighbors(int _k_ring, ContactInfo& _contact_info) const;

private:
	// Utility functions
	// 
	// Function to compute the permutation vector that orders the unordered boundary edges.
	// The permutation vector holds, for each element in the final order,
	// the corresponding original index of the edge from 'unordered_edges'.
	void compute_edge_order_permutation(
		const OpenPolyMesh& mesh,
		const std::vector<OpenMesh::EdgeHandle>& unordered_edges,
		std::vector<int>& permutation_out) const;
	// Template helper: Reorder any vector 'original' using the permutation vector.
	// 'permutation' holds original indices in the new order.
	template<typename T>
	std::vector<T> reorder_vector(const std::vector<T>& original, const std::vector<int>& permutation) const
	{
		std::vector<T> reordered;
		reordered.reserve(original.size());
		for (int idx : permutation) {
			if (idx >= 0 && idx < static_cast<int>(original.size())) {
				reordered.push_back(original[idx]);
			}
		}
		return reordered;
	}

	// Compute k-ring neighbors in a given region.
	// - The 0-ring is the set of starting vertices.
	// - For each level r (r >= 1), the r-ring is made of new vertices/edges/faces
	//   adjacent to the (r - 1)-ring vertices.
	// - A halfedge qualifies if either its face or its opposite face is in the allowed region.
	// - Global visited sets ensure elements are only added once.
	void ComputeKRingsRegion(const OpenPolyMesh& mesh,
		const std::vector<OpenMesh::VertexHandle>& startVerts,
		int k,
		const std::unordered_set<int>& allowedFaces, // allowed face indices in the region
		std::vector<std::vector<OpenMesh::VertexHandle>>& ringVertices,
		std::vector<std::vector<OpenMesh::EdgeHandle>>& ringEdges,
		std::vector<std::vector<OpenMesh::FaceHandle>>& ringFaces) const;

private:
	const OpenPolyMesh* base_mesh_;
	const vector<FaceCluster::ClusterInfo>* face_cluster_; // the face cluster info of the base mesh
	std::unordered_map<int, int> part_to_cluster_map_;

	vector<ContactInfo> contact_infos_; // all the contact infos between parts


};

