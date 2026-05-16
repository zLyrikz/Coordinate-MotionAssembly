#include "SurfaceContactInfo.h"
#include "DistributeUncertainFace.h"
#include <algorithm>
#include <iostream>
using std::cout;
using std::endl;
SurfaceContactInfo::SurfaceContactInfo(const OpenPolyMesh& _base_mesh, const vector<FaceCluster::ClusterInfo>& _face_cluster)
{
	base_mesh_ = &_base_mesh;
	face_cluster_ = &_face_cluster;
	int num_parts = face_cluster_->size();
	part_to_cluster_map_.clear();
	for (int iCluster = 0; iCluster < num_parts; ++iCluster)
	{
		const auto& cluster = (*face_cluster_)[iCluster];
		if (cluster.face_ids_.size() != 1) {
			cout << "!!!!!!!!!!!!!!!!!!ERROR!!!!!!!!!!!!!: SurfaceContactInfo::SurfaceContactInfo: face_ids_ size is not 1!" << endl;
			continue;
		}
		int part_id = cluster.space_ids_[0];
		part_to_cluster_map_[part_id] = iCluster; // map part id to cluster id
	}


	//FindContactInfo(_k_ring, nullptr, false);
}

bool SurfaceContactInfo::FindPairContactInfo(int _k_ring, int _part_id1, int _part_id2, ContactInfo& _out, RenderElements* _render, bool _debug)
{
	int smaller_part_id = std::min(_part_id1, _part_id2);
	int larger_part_id = std::max(_part_id1, _part_id2);

	bool is_in_contact = ComputeContactEdges(smaller_part_id, larger_part_id, _out); // contact_infos_ is initialized with one element
	if (!is_in_contact)
	{
		return false; // no contact between the two parts
	}
	// compute k-ring neighbors for the contact edges
	ComputeKRingNeighbors(_k_ring, _out); // k_ring = 1, can be changed later
	return true; // contact found, k-ring neighbors computed
}

void SurfaceContactInfo::FindAllContactEdges(RenderElements* _render, bool _debug)
{
	int num_parts = face_cluster_->size();

	// ================================================================================
	// 1. compute contact_edges
	// ================================================================================
	for (int iCluster = 0; iCluster < num_parts; ++iCluster)
	{
		const auto& cluster = (*face_cluster_)[iCluster];
		if (cluster.face_ids_.size() != 1)
		{
			cout << "!!!!!!!!!!!!!!!!!!ERROR!!!!!!!!!!!!!: SurfaceContactInfo::FindContactInfo: face_ids_ size is not 1!" << endl;
			continue;
		}

		int part_id = cluster.space_ids_[0];
		int face_group_id = 0; // we assume each cluster has only one face group
		vector<OpenMesh::EdgeHandle> boundary_edges;
		vector<std::pair<int, int>> map_edge2neighobr_cluster;
		std::unordered_set<std::pair<int, int>, DistributeUncertainFace::PairHash> neighbor_cluster_facegroup_ids;// not used
		DistributeUncertainFace::FindFaceGroupNeighborInfo(base_mesh_, iCluster, face_group_id, *face_cluster_, boundary_edges, map_edge2neighobr_cluster, neighbor_cluster_facegroup_ids);

		// arrange the boundary edges so that it is in order
		if (boundary_edges.size() < 2)
		{
			cout << "!!!!!!!!!!!!!!!!!!ERROR!!!!!!!!!!!!!: SurfaceContactInfo::FindContactInfo: boundary edges size is less than 2!" << endl;
			continue;
		}

		// make the edges ordered
		std::vector<int> edge_order_permutation;
		compute_edge_order_permutation(*base_mesh_, boundary_edges, edge_order_permutation);
		// reorder the boundary edges using the permutation
		vector<OpenMesh::EdgeHandle> orderd_boundary_edges = reorder_vector(boundary_edges, edge_order_permutation);
		vector<std::pair<int, int>> map_orderd_edge2neighbor_cluster = reorder_vector(map_edge2neighobr_cluster, edge_order_permutation);

		// each edge has a label: its neighbor the cluster id, stored in map_orderd_edge2neighbor_cluster
		// when the edge is ordered, the labels are nicely grouped: same labels are consecutive
		// identify the first edge in the edge sequence that has the same label
		// notice that the first edge is NOT always the first in its group, so we can NOT start from 0
		vector<int> first_edge_in_group;
		int first_label = map_orderd_edge2neighbor_cluster[0].first; // first label of the edge
		int last_label = map_orderd_edge2neighbor_cluster.back().first; // last label of the edge
		int current_label = -1; // current label of the edge
		for (size_t i = 0; i < orderd_boundary_edges.size(); ++i)
		{
			if (i == 0 && first_label == last_label)
			{
				// this means that this edge sequence starts at the back of the orderd_boundary_edges, and ends at the front, 
				// we will add this until the end of the first_edge_in_group
				current_label = first_label;// a heck that avoid adding first edge in group
			}

			int label = map_orderd_edge2neighbor_cluster[i].first;
			if (label != current_label)
			{
				first_edge_in_group.push_back(i);
				current_label = label;
			}
		}

		// convert the orderd_boundary_edges to halfedges
		// the direction of the halfedge points along the ordered boundary edges: 
		// orderd_boundary_halfedges[i] to vertex should be the from vertex of orderd_boundary_halfedges[i+1] 
		vector<OpenMesh::HalfedgeHandle> orderd_boundary_halfedges(orderd_boundary_edges.size());
		for (size_t i = 0; i < orderd_boundary_edges.size(); ++i)
		{
			OpenMesh::HalfedgeHandle halfedge0 = base_mesh_->halfedge_handle(orderd_boundary_edges[i], 0); // get one halfedge of the edge
			OpenMesh::EdgeHandle next_edge = orderd_boundary_edges[i + 1 <= orderd_boundary_edges.size() - 1 ? i + 1 : 0]; // wrap around to the first edge if this is the last edge
			OpenMesh::HalfedgeHandle next_halfedge = base_mesh_->halfedge_handle(next_edge, 0); // get the halfedge of the next edge

			int to_vertex_current = base_mesh_->to_vertex_handle(halfedge0).idx();
			if (to_vertex_current == base_mesh_->to_vertex_handle(next_halfedge).idx() ||
				to_vertex_current == base_mesh_->from_vertex_handle(next_halfedge).idx())
			{
				// the current halfedge points to the next edge, so it is in the correct direction
				orderd_boundary_halfedges[i] = halfedge0; // keep the current halfedge as it is
			}
			else
			{
				// the current halfedge points to the opposite direction of the next edge, so we need to reverse it
				orderd_boundary_halfedges[i] = base_mesh_->opposite_halfedge_handle(halfedge0);
			}
		}

		for (int i = 0; i < first_edge_in_group.size(); ++i)
		{
			int start_index = first_edge_in_group[i];
			int neighbor_cluster_id = map_orderd_edge2neighbor_cluster[start_index].first; // the label of the edge is the part id of the other part
			int neighbor_part_id = (*face_cluster_)[neighbor_cluster_id].space_ids_[0]; // the part id of the neighbor part

			if (neighbor_part_id <= part_id) // avoid adding duplicated contact info
			{
				continue; // skip the neighbor part that has part id <= this part id
			}


			ContactInfo contact_info;
			contact_info.part_id1 = part_id;
			contact_info.part_id2 = neighbor_part_id; // the label of the edge is the part id of the other part

			// extract the contact edges from the ordered boundary edges
			// consider the case when end_index wraps around to the beginning of the orderd_boundary_edges
			int end_index = (i + 1 < first_edge_in_group.size()) ? first_edge_in_group[i + 1] : first_edge_in_group[0]; // wrap around to the first edge if this is the last group
			if (end_index < start_index) {
				// wrap around case
				for (int j = start_index; j < orderd_boundary_edges.size(); ++j) {
					contact_info.contact_edges.push_back(orderd_boundary_halfedges[j]);
				}
				for (int j = 0; j < end_index; ++j) {
					contact_info.contact_edges.push_back(orderd_boundary_halfedges[j]);
				}
			}
			else {
				for (int j = start_index; j < end_index; ++j) {
					contact_info.contact_edges.push_back(orderd_boundary_halfedges[j]);
				}
			}

			//contact_info.contact_vertices.reserve(contact_info.contact_edges.size());
			//for (const auto& heh : contact_info.contact_edges) {
			//	// get the vertex handle from the halfedge
			//	OpenMesh::VertexHandle vh = base_mesh_->to_vertex_handle(heh);
			//	contact_info.contact_vertices.push_back(vh);
			//}

			contact_infos_.push_back(contact_info);
		}

	}

}

void SurfaceContactInfo::FindAllContactInfo(int _k_ring, RenderElements* _render, bool _debug)
{
	int num_parts = face_cluster_->size();

	FindAllContactEdges(_render, _debug);
	if (0) 
	{
		// ================================================================================
		// 1. compute contact_edges // the following code is integrated to FindAllContactEdges
		// ================================================================================
		for (int iCluster = 0; iCluster < num_parts; ++iCluster)
		{
			const auto& cluster = (*face_cluster_)[iCluster];
			if (cluster.face_ids_.size() != 1)
			{
				cout << "!!!!!!!!!!!!!!!!!!ERROR!!!!!!!!!!!!!: SurfaceContactInfo::FindContactInfo: face_ids_ size is not 1!" << endl;
				continue;
			}

			int part_id = cluster.space_ids_[0];
			int face_group_id = 0; // we assume each cluster has only one face group
			vector<OpenMesh::EdgeHandle> boundary_edges;
			vector<std::pair<int, int>> map_edge2neighobr_cluster;
			std::unordered_set<std::pair<int, int>, DistributeUncertainFace::PairHash> neighbor_cluster_facegroup_ids;// not used
			DistributeUncertainFace::FindFaceGroupNeighborInfo(base_mesh_, iCluster, face_group_id, *face_cluster_, boundary_edges, map_edge2neighobr_cluster, neighbor_cluster_facegroup_ids);

			// arrange the boundary edges so that it is in order
			if (boundary_edges.size() < 2)
			{
				cout << "!!!!!!!!!!!!!!!!!!ERROR!!!!!!!!!!!!!: SurfaceContactInfo::FindContactInfo: boundary edges size is less than 2!" << endl;
				continue;
			}

			// make the edges ordered
			std::vector<int> edge_order_permutation;
			compute_edge_order_permutation(*base_mesh_, boundary_edges, edge_order_permutation);
			// reorder the boundary edges using the permutation
			vector<OpenMesh::EdgeHandle> orderd_boundary_edges = reorder_vector(boundary_edges, edge_order_permutation);
			vector<std::pair<int, int>> map_orderd_edge2neighbor_cluster = reorder_vector(map_edge2neighobr_cluster, edge_order_permutation);

			// each edge has a label: its neighbor the cluster id, stored in map_orderd_edge2neighbor_cluster
			// when the edge is ordered, the labels are nicely grouped: same labels are consecutive
			// identify the first edge in the edge sequence that has the same label
			// notice that the first edge is NOT always the first in its group, so we can NOT start from 0
			vector<int> first_edge_in_group;
			int first_label = map_orderd_edge2neighbor_cluster[0].first; // first label of the edge
			int last_label = map_orderd_edge2neighbor_cluster.back().first; // last label of the edge
			int current_label = -1; // current label of the edge
			for (size_t i = 0; i < orderd_boundary_edges.size(); ++i)
			{
				if (i == 0 && first_label == last_label)
				{
					// this means that this edge sequence starts at the back of the orderd_boundary_edges, and ends at the front, 
					// we will add this until the end of the first_edge_in_group
					current_label = first_label;// a heck that avoid adding first edge in group
				}

				int label = map_orderd_edge2neighbor_cluster[i].first;
				if (label != current_label)
				{
					first_edge_in_group.push_back(i);
					current_label = label;
				}
			}

			// convert the orderd_boundary_edges to halfedges
			// the direction of the halfedge points along the ordered boundary edges: 
			// orderd_boundary_halfedges[i] to vertex should be the from vertex of orderd_boundary_halfedges[i+1] 
			vector<OpenMesh::HalfedgeHandle> orderd_boundary_halfedges(orderd_boundary_edges.size());
			for (size_t i = 0; i < orderd_boundary_edges.size(); ++i)
			{
				OpenMesh::HalfedgeHandle halfedge0 = base_mesh_->halfedge_handle(orderd_boundary_edges[i], 0); // get one halfedge of the edge
				OpenMesh::EdgeHandle next_edge = orderd_boundary_edges[i + 1 <= orderd_boundary_edges.size() - 1 ? i + 1 : 0]; // wrap around to the first edge if this is the last edge
				OpenMesh::HalfedgeHandle next_halfedge = base_mesh_->halfedge_handle(next_edge, 0); // get the halfedge of the next edge

				int to_vertex_current = base_mesh_->to_vertex_handle(halfedge0).idx();
				if (to_vertex_current == base_mesh_->to_vertex_handle(next_halfedge).idx() ||
					to_vertex_current == base_mesh_->from_vertex_handle(next_halfedge).idx())
				{
					// the current halfedge points to the next edge, so it is in the correct direction
					orderd_boundary_halfedges[i] = halfedge0; // keep the current halfedge as it is
				}
				else
				{
					// the current halfedge points to the opposite direction of the next edge, so we need to reverse it
					orderd_boundary_halfedges[i] = base_mesh_->opposite_halfedge_handle(halfedge0);
				}
			}

			for (int i = 0; i < first_edge_in_group.size(); ++i)
			{
				int start_index = first_edge_in_group[i];
				int neighbor_cluster_id = map_orderd_edge2neighbor_cluster[start_index].first; // the label of the edge is the part id of the other part
				int neighbor_part_id = (*face_cluster_)[neighbor_cluster_id].space_ids_[0]; // the part id of the neighbor part

				if (neighbor_part_id <= part_id) // avoid adding duplicated contact info
				{
					continue; // skip the neighbor part that has part id <= this part id
				}


				ContactInfo contact_info;
				contact_info.part_id1 = part_id;
				contact_info.part_id2 = neighbor_part_id; // the label of the edge is the part id of the other part

				// extract the contact edges from the ordered boundary edges
				// consider the case when end_index wraps around to the beginning of the orderd_boundary_edges
				int end_index = (i + 1 < first_edge_in_group.size()) ? first_edge_in_group[i + 1] : first_edge_in_group[0]; // wrap around to the first edge if this is the last group
				if (end_index < start_index) {
					// wrap around case
					for (int j = start_index; j < orderd_boundary_edges.size(); ++j) {
						contact_info.contact_edges.push_back(orderd_boundary_halfedges[j]);
					}
					for (int j = 0; j < end_index; ++j) {
						contact_info.contact_edges.push_back(orderd_boundary_halfedges[j]);
					}
				}
				else {
					for (int j = start_index; j < end_index; ++j) {
						contact_info.contact_edges.push_back(orderd_boundary_halfedges[j]);
					}
				}

				//contact_info.contact_vertices.reserve(contact_info.contact_edges.size());
				//for (const auto& heh : contact_info.contact_edges) {
				//	// get the vertex handle from the halfedge
				//	OpenMesh::VertexHandle vh = base_mesh_->to_vertex_handle(heh);
				//	contact_info.contact_vertices.push_back(vh);
				//}

				contact_infos_.push_back(contact_info);
			}

		}
	}

	// ================================================================================
    // 2. compute k-ring neighbors for each contact edge
    // ================================================================================
	// create a map, from part_id to cluster id

    for (auto& contact_info : contact_infos_) 
    {
		ComputeKRingNeighbors(_k_ring, contact_info);
		{
			//const int part_id1 = contact_info.part_id1;
			//const int part_id2 = contact_info.part_id2;
	  //      const auto& cluster1 = (*face_cluster_)[part_to_cluster_map_[part_id1]];
			//const auto& cluster2 = (*face_cluster_)[part_to_cluster_map_[part_id2]];

	  //      std::unordered_set<int> allowedFaces;// a quick lookup that tells whether a given face belongs to a given cluster
	  //      // Since you assume face_ids_.size() == 1, iterate through that one region.
	  //      for (int fid : cluster1.face_ids_[0]) {
	  //          allowedFaces.insert(fid);
	  //      }
			//for (int fid : cluster2.face_ids_[0]) {
			//	allowedFaces.insert(fid);
			//}

			//// For each contact edge, compute the k-ring neighbors.

	  //      // Extract starting vertices from the contact edges.
	  //      std::vector<OpenMesh::VertexHandle> startVerts;
	  //      for (auto he : contact_info.contact_edges) {
	  //          OpenMesh::VertexHandle v_from = base_mesh_->from_vertex_handle(he);
	  //          OpenMesh::VertexHandle v_to = base_mesh_->to_vertex_handle(he);
	  //          if (std::find(startVerts.begin(), startVerts.end(), v_from) == startVerts.end())
	  //              startVerts.push_back(v_from);
	  //          if (std::find(startVerts.begin(), startVerts.end(), v_to) == startVerts.end())
	  //              startVerts.push_back(v_to);
	  //      }


			//// Compute k-ring neighbors for this edge.
			//std::vector<std::vector<OpenMesh::VertexHandle>> ringVertices;
			//std::vector<std::vector<OpenMesh::EdgeHandle>> ringEdges;
			//std::vector<std::vector<OpenMesh::FaceHandle>> ringFaces;
			//ComputeKRingsRegion(*base_mesh_, startVerts, _k_ring, allowedFaces, ringVertices, ringEdges, ringFaces);
			//// Store the k-ring neighbors in the contact info.
			//contact_info.k_ring_vertices = ringVertices;
			//contact_info.k_ring_edges = ringEdges;
			//contact_info.k_ring_faces = ringFaces;
		}
	}

}

bool SurfaceContactInfo::ComputeContactEdges(int _smaller_part_id, int _larger_part_id, ContactInfo& _out) const
{
	// get the cluster id of the smaller part, with const part_to_cluster_map_
	if (part_to_cluster_map_.find(_smaller_part_id) == part_to_cluster_map_.end() ||
		part_to_cluster_map_.find(_larger_part_id) == part_to_cluster_map_.end())
	{
		cout << "ERROR: SurfaceContactInfo::ComputeContactEdges: part id not found in part_to_cluster_map_!" << endl;
		return false; // part id not found in the map
	}
	auto it = part_to_cluster_map_.find(_smaller_part_id);
	int iCluster = it->second; // get the cluster id of the smaller part

	const auto& cluster = (*face_cluster_)[iCluster];
	if (cluster.face_ids_.size() != 1)
	{
		cout << "!!!!!!!!!!!!!!!!!!ERROR!!!!!!!!!!!!!: SurfaceContactInfo::FindContactInfo: face_ids_ size is not 1!" << endl;
		return false;
	}

	int part_id = cluster.space_ids_[0];
	int face_group_id = 0; // we assume each cluster has only one face group
	vector<OpenMesh::EdgeHandle> boundary_edges;
	vector<std::pair<int, int>> map_edge2neighobr_cluster;
	std::unordered_set<std::pair<int, int>, DistributeUncertainFace::PairHash> neighbor_cluster_facegroup_ids;// not used
	DistributeUncertainFace::FindFaceGroupNeighborInfo(base_mesh_, iCluster, face_group_id, *face_cluster_, boundary_edges, map_edge2neighobr_cluster, neighbor_cluster_facegroup_ids);

	// arrange the boundary edges so that it is in order
	if (boundary_edges.size() < 2)
	{
		cout << "!!!!!!!!!!!!!!!!!!ERROR!!!!!!!!!!!!!: SurfaceContactInfo::FindContactInfo: boundary edges size is less than 2!" << endl;
		return false;
	}

	// make the edges ordered
	std::vector<int> edge_order_permutation;
	compute_edge_order_permutation(*base_mesh_, boundary_edges, edge_order_permutation);
	// reorder the boundary edges using the permutation
	vector<OpenMesh::EdgeHandle> orderd_boundary_edges = reorder_vector(boundary_edges, edge_order_permutation);
	vector<std::pair<int, int>> map_orderd_edge2neighbor_cluster = reorder_vector(map_edge2neighobr_cluster, edge_order_permutation);

	// each edge has a label: its neighbor the cluster id, stored in map_orderd_edge2neighbor_cluster
	// when the edge is ordered, the labels are nicely grouped: same labels are consecutive
	// identify the first edge in the edge sequence that has the same label
	// notice that the first edge is NOT always the first in its group, so we can NOT start from 0
	vector<int> first_edge_in_group;
	int first_label = map_orderd_edge2neighbor_cluster[0].first; // first label of the edge
	int last_label = map_orderd_edge2neighbor_cluster.back().first; // last label of the edge
	int current_label = -1; // current label of the edge
	for (size_t i = 0; i < orderd_boundary_edges.size(); ++i)
	{
		if (i == 0 && first_label == last_label)
		{
			// this means that this edge sequence starts at the back of the orderd_boundary_edges, and ends at the front, 
			// we will add this until the end of the first_edge_in_group
			current_label = first_label;// a heck that avoid adding first edge in group
		}

		int label = map_orderd_edge2neighbor_cluster[i].first;
		if (label != current_label)
		{
			first_edge_in_group.push_back(i);
			current_label = label;
		}
	}

	// convert the orderd_boundary_edges to halfedges
	// the direction of the halfedge points along the ordered boundary edges: 
	// orderd_boundary_halfedges[i] to vertex should be the from vertex of orderd_boundary_halfedges[i+1] 
	vector<OpenMesh::HalfedgeHandle> orderd_boundary_halfedges(orderd_boundary_edges.size());
	for (size_t i = 0; i < orderd_boundary_edges.size(); ++i)
	{
		OpenMesh::HalfedgeHandle halfedge0 = base_mesh_->halfedge_handle(orderd_boundary_edges[i], 0); // get one halfedge of the edge
		OpenMesh::EdgeHandle next_edge = orderd_boundary_edges[i + 1 <= orderd_boundary_edges.size() - 1 ? i + 1 : 0]; // wrap around to the first edge if this is the last edge
		OpenMesh::HalfedgeHandle next_halfedge = base_mesh_->halfedge_handle(next_edge, 0); // get the halfedge of the next edge

		int to_vertex_current = base_mesh_->to_vertex_handle(halfedge0).idx();
		if (to_vertex_current == base_mesh_->to_vertex_handle(next_halfedge).idx() ||
			to_vertex_current == base_mesh_->from_vertex_handle(next_halfedge).idx())
		{
			// the current halfedge points to the next edge, so it is in the correct direction
			orderd_boundary_halfedges[i] = halfedge0; // keep the current halfedge as it is
		}
		else
		{
			// the current halfedge points to the opposite direction of the next edge, so we need to reverse it
			orderd_boundary_halfedges[i] = base_mesh_->opposite_halfedge_handle(halfedge0);
		}
	}

	bool find_contact = false; // whether we find contact edges between the two parts
	for (int i = 0; i < first_edge_in_group.size(); ++i)
	{
		int start_index = first_edge_in_group[i];
		int neighbor_cluster_id = map_orderd_edge2neighbor_cluster[start_index].first; // the label of the edge is the part id of the other part
		int neighbor_part_id = -1; 
		if (neighbor_cluster_id >= 0)
		{
			neighbor_part_id = (*face_cluster_)[neighbor_cluster_id].space_ids_[0]; // the part id of the neighbor part
		}
		//else
		//{
		//	cout << "ERROR: SurfaceContactInfo::ComputeContactEdges: neighbor_cluster_id is negative!" << endl;
		//	continue; // skip this edge if the neighbor cluster id is negative
		//}
		if (_larger_part_id != neighbor_part_id) // avoid adding duplicated contact info
		{
			continue;
		}
		else
		{
			find_contact = true; // we found contact edges between the two parts

			_out.part_id1 = part_id;
			_out.part_id2 = neighbor_part_id; // the label of the edge is the part id of the other part
			assert(_smaller_part_id == part_id);
			assert(_larger_part_id == neighbor_part_id); 

			// extract the contact edges from the ordered boundary edges
			// consider the case when end_index wraps around to the beginning of the orderd_boundary_edges
			int end_index = (i + 1 < first_edge_in_group.size()) ? first_edge_in_group[i + 1] : first_edge_in_group[0]; // wrap around to the first edge if this is the last group
			if (end_index < start_index) {
				// wrap around case
				for (int j = start_index; j < orderd_boundary_edges.size(); ++j) {
					_out.contact_edges.push_back(orderd_boundary_halfedges[j]);
				}
				for (int j = 0; j < end_index; ++j) {
					_out.contact_edges.push_back(orderd_boundary_halfedges[j]);
				}
			}
			else {
				for (int j = start_index; j < end_index; ++j) {
					_out.contact_edges.push_back(orderd_boundary_halfedges[j]);
				}
			}

			//contact_info.contact_vertices.reserve(contact_info.contact_edges.size());
			//for (const auto& heh : contact_info.contact_edges) {
			//	// get the vertex handle from the halfedge
			//	OpenMesh::VertexHandle vh = base_mesh_->to_vertex_handle(heh);
			//	contact_info.contact_vertices.push_back(vh);
			//}
			break;
		}
	}

	return find_contact; // return whether we found contact edges between the two parts
}

void SurfaceContactInfo::ComputeKRingNeighbors_NotDifferentiateParts(int _k_ring, ContactInfo& _contact_info) const
{
	const int part_id1 = _contact_info.part_id1;
	const int part_id2 = _contact_info.part_id2;
	auto it1 = part_to_cluster_map_.find(part_id1);
	auto it2 = part_to_cluster_map_.find(part_id2);
	const auto& cluster1 = (*face_cluster_)[it1->second];
	const auto& cluster2 = (*face_cluster_)[it2->second];

	std::unordered_set<int> allowedFaces;// a quick lookup that tells whether a given face belongs to a given cluster
	// Since you assume face_ids_.size() == 1, iterate through that one region.
	for (int fid : cluster1.face_ids_[0]) {
		allowedFaces.insert(fid);
	}
	for (int fid : cluster2.face_ids_[0]) {
		allowedFaces.insert(fid);
	}

	// For each contact edge, compute the k-ring neighbors.

	// Extract starting vertices from the contact edges.
	std::vector<OpenMesh::VertexHandle> startVerts;
	for (auto he : _contact_info.contact_edges) {
		OpenMesh::VertexHandle v_from = base_mesh_->from_vertex_handle(he);
		OpenMesh::VertexHandle v_to = base_mesh_->to_vertex_handle(he);
		if (std::find(startVerts.begin(), startVerts.end(), v_from) == startVerts.end())
			startVerts.push_back(v_from);
		if (std::find(startVerts.begin(), startVerts.end(), v_to) == startVerts.end())
			startVerts.push_back(v_to);
	}


	// Compute k-ring neighbors for this edge.
	std::vector<std::vector<OpenMesh::VertexHandle>> ringVertices;
	std::vector<std::vector<OpenMesh::EdgeHandle>> ringEdges;
	std::vector<std::vector<OpenMesh::FaceHandle>> ringFaces;
	ComputeKRingsRegion(*base_mesh_, startVerts, _k_ring, allowedFaces, ringVertices, ringEdges, ringFaces);
	// Store the k-ring neighbors in the contact info.
	_contact_info.k_ring_vertices = ringVertices;
	_contact_info.k_ring_edges = ringEdges;
	_contact_info.k_ring_faces = ringFaces;

}

void SurfaceContactInfo::ComputeKRingNeighbors(int _k_ring, ContactInfo& _contact_info) const
{
	const int part_id1 = _contact_info.part_id1;
	const int part_id2 = _contact_info.part_id2;
	auto it1 = part_to_cluster_map_.find(part_id1);
	auto it2 = part_to_cluster_map_.find(part_id2);
	const auto& cluster1 = (*face_cluster_)[it1->second];
	const auto& cluster2 = (*face_cluster_)[it2->second];

	std::unordered_set<int> allowedFaces1;// a quick lookup that tells whether a given face belongs to a given cluster
	// Since you assume face_ids_.size() == 1, iterate through that one region.
	for (int fid : cluster1.face_ids_[0]) {
		allowedFaces1.insert(fid);
	}
	std::unordered_set<int> allowedFaces2;// a quick lookup that tells whether a given face belongs to a given cluster
	for (int fid : cluster2.face_ids_[0]) {
		allowedFaces2.insert(fid);
	}

	// For each contact edge, compute the k-ring neighbors.

	// Extract starting vertices from the contact edges.
	std::vector<OpenMesh::VertexHandle> startVerts;
	for (auto he : _contact_info.contact_edges) {
		OpenMesh::VertexHandle v_from = base_mesh_->from_vertex_handle(he);
		OpenMesh::VertexHandle v_to = base_mesh_->to_vertex_handle(he);
		if (std::find(startVerts.begin(), startVerts.end(), v_from) == startVerts.end())
			startVerts.push_back(v_from);
		if (std::find(startVerts.begin(), startVerts.end(), v_to) == startVerts.end())
			startVerts.push_back(v_to);
	}


	// Compute k-ring neighbors for this edge.
	std::vector<std::vector<OpenMesh::VertexHandle>> ringVertices1;
	std::vector<std::vector<OpenMesh::EdgeHandle>> ringEdges1;
	std::vector<std::vector<OpenMesh::FaceHandle>> ringFaces1;
	ComputeKRingsRegion(*base_mesh_, startVerts, _k_ring, allowedFaces1, ringVertices1, ringEdges1, ringFaces1);
	// Store the k-ring neighbors in the contact info.
	_contact_info.k_ring_vertices_part1 = ringVertices1;
	_contact_info.k_ring_edges_part1 = ringEdges1;
	_contact_info.k_ring_faces_part1 = ringFaces1;

	std::vector<std::vector<OpenMesh::VertexHandle>> ringVertices2;
	std::vector<std::vector<OpenMesh::EdgeHandle>> ringEdges2;
	std::vector<std::vector<OpenMesh::FaceHandle>> ringFaces2;
	ComputeKRingsRegion(*base_mesh_, startVerts, _k_ring, allowedFaces2, ringVertices2, ringEdges2, ringFaces2);
	// Store the k-ring neighbors in the contact info.
	_contact_info.k_ring_vertices_part2 = ringVertices2;
	_contact_info.k_ring_edges_part2 = ringEdges2;
	_contact_info.k_ring_faces_part2 = ringFaces2;

	// combine the k-ring neighbors from both parts
	_contact_info.k_ring_vertices.clear();
	_contact_info.k_ring_edges.clear();
	_contact_info.k_ring_faces.clear();
	for (const auto& ring : ringVertices1) {
		_contact_info.k_ring_vertices.push_back(ring);
	}
	for (const auto& ring : ringEdges1) {
		_contact_info.k_ring_edges.push_back(ring);
	}
	for (const auto& ring : ringFaces1) {
		_contact_info.k_ring_faces.push_back(ring);
	}
	for (const auto& ring : ringVertices2) {
		_contact_info.k_ring_vertices.push_back(ring);
	}
	for (const auto& ring : ringEdges2) {
		_contact_info.k_ring_edges.push_back(ring);
	}
	for (const auto& ring : ringFaces2) {
		_contact_info.k_ring_faces.push_back(ring);
	}
}


void SurfaceContactInfo::compute_edge_order_permutation(const OpenPolyMesh& mesh, const std::vector<OpenMesh::EdgeHandle>& unordered_edges, std::vector<int>& permutation_out) const
{
    using EdgeHandle = OpenMesh::EdgeHandle;
    using HalfedgeHandle = OpenMesh::HalfedgeHandle;
    using VertexHandle = OpenMesh::VertexHandle;

    // Build a mapping from each edge's unique id to its original index.
    std::unordered_map<int, int> edge_to_origin;
    // And build a mapping from vertex index to all incident unordered edges.
    std::unordered_map<int, std::vector<EdgeHandle>> vertex_to_edges;

    for (size_t i = 0; i < unordered_edges.size(); i++) {
        EdgeHandle eh = unordered_edges[i];
        edge_to_origin[eh.idx()] = static_cast<int>(i);

        // Get endpoints (using any halfedge; orientation is arbitrary)
        HalfedgeHandle h = mesh.halfedge_handle(eh, 0);
        VertexHandle v1 = mesh.from_vertex_handle(h);
        VertexHandle v2 = mesh.to_vertex_handle(h);
        vertex_to_edges[v1.idx()].push_back(eh);
        vertex_to_edges[v2.idx()].push_back(eh);
    }

    permutation_out.clear();
    if (unordered_edges.empty())
        return;

    std::unordered_set<int> visited;

    // Start with the first edge (arbitrary choice) in the unordered vector.
    EdgeHandle current_edge = unordered_edges[0];
    HalfedgeHandle h = mesh.halfedge_handle(current_edge, 0);
    VertexHandle start_vertex = mesh.from_vertex_handle(h);
    VertexHandle next_vertex = mesh.to_vertex_handle(h);

    // Record the original index of the starting edge.
    permutation_out.push_back(edge_to_origin[current_edge.idx()]);
    visited.insert(current_edge.idx());

    // Set the current vertex to the endpoint of the starting edge.
    int current_vertex = next_vertex.idx();

    // Traverse the connectivity: at each step, choose an unvisited edge
    // that is incident to the current vertex.
    while (visited.size() < unordered_edges.size()) {
        auto it = vertex_to_edges.find(current_vertex);
        if (it == vertex_to_edges.end())
            break;  // Fail-safe: No edge at this vertex.

        const auto& candidates = it->second;
        bool found = false;
        EdgeHandle next_edge;

        for (const auto& candidate : candidates) {
            if (visited.find(candidate.idx()) != visited.end())
                continue;
            next_edge = candidate;
            found = true;
            break;
        }

        if (!found)
            break;  // No unvisited candidate, so we stop the traversal.

        // Record the corresponding original index.
        permutation_out.push_back(edge_to_origin[next_edge.idx()]);
        visited.insert(next_edge.idx());

        // Determine the next vertex to continue with.
        HalfedgeHandle next_h = mesh.halfedge_handle(next_edge, 0);
        VertexHandle cand1 = mesh.from_vertex_handle(next_h);
        VertexHandle cand2 = mesh.to_vertex_handle(next_h);
        // Pick the endpoint that is not equal to the current vertex.
        current_vertex = (cand1.idx() == current_vertex) ? cand2.idx() : cand1.idx();
    }
}


void SurfaceContactInfo::ComputeKRingsRegion(
    const OpenPolyMesh& mesh,
    const std::vector<OpenMesh::VertexHandle>& startVerts,
    int k,
    const std::unordered_set<int>& allowedFaces,
    std::vector<std::vector<OpenMesh::VertexHandle>>& ringVertices,
    std::vector<std::vector<OpenMesh::EdgeHandle>>& ringEdges,
    std::vector<std::vector<OpenMesh::FaceHandle>>& ringFaces) const
{
    std::unordered_set<int> visitedVerts;
    std::unordered_set<int> visitedEdges;
    std::unordered_set<int> visitedFaces;

    for (const auto& v : startVerts)
        visitedVerts.insert(v.idx());

    std::vector<OpenMesh::VertexHandle> currentRing = startVerts;

    for (int level = 0; level < k; ++level) {
        std::vector<OpenMesh::VertexHandle> nextRing;
        std::vector<OpenMesh::EdgeHandle> nextEdges;
        std::vector<OpenMesh::FaceHandle> nextFaces;

        for (const auto& v : currentRing) {
            for (auto heIt = mesh.cvoh_iter(v); heIt.is_valid(); ++heIt) {
                OpenMesh::HalfedgeHandle he = *heIt;
                OpenMesh::EdgeHandle eh = mesh.edge_handle(he);

                bool qualifies = false;
                OpenMesh::FaceHandle fh1 = mesh.face_handle(he);
                if (fh1.is_valid() && allowedFaces.find(fh1.idx()) != allowedFaces.end())
                    qualifies = true;
                else {
                    OpenMesh::HalfedgeHandle opp_he = mesh.opposite_halfedge_handle(he);
                    OpenMesh::FaceHandle fh2 = mesh.face_handle(opp_he);
                    if (fh2.is_valid() && allowedFaces.find(fh2.idx()) != allowedFaces.end())
                        qualifies = true;
                }
                if (!qualifies)
                    continue;

                if (visitedEdges.insert(eh.idx()).second)
                    nextEdges.push_back(eh);

                if (fh1.is_valid() && allowedFaces.count(fh1.idx()) && visitedFaces.insert(fh1.idx()).second)
                    nextFaces.push_back(fh1);

                OpenMesh::HalfedgeHandle opp_he = mesh.opposite_halfedge_handle(he);
                OpenMesh::FaceHandle fh2 = mesh.face_handle(opp_he);
                if (fh2.is_valid() && allowedFaces.count(fh2.idx()) && visitedFaces.insert(fh2.idx()).second)
                    nextFaces.push_back(fh2);

                OpenMesh::VertexHandle nb = mesh.to_vertex_handle(he);
                if (visitedVerts.insert(nb.idx()).second)
                    nextRing.push_back(nb);
            }
        }

        if (nextRing.empty())
            break;

        ringVertices.push_back(nextRing);
        ringEdges.push_back(nextEdges);
        ringFaces.push_back(nextFaces);

        currentRing = nextRing;
    }
}
