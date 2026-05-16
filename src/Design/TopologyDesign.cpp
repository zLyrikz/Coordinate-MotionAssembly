#include "TopologyDesign.h"
#include "RedistributeFaces.h"
#include "SurfaceContactInfo.h"
#include "SplitMeshEdge.h"

#include <algorithm>
#include <queue>
#include <unordered_set>
using std::cout;
using std::endl;
TopologyDesign::TopologyDesign(OpenPolyMesh& _base_mesh, const vector<FaceCluster::ClusterInfo>& _original_face_cluster, const vector<array<int, 2>>& _key_contact_pairs, const PartGraph& _part_graph)
{
	base_mesh_ = &_base_mesh;
	original_face_cluster_ = &_original_face_cluster;
	key_contact_pairs_ = &_key_contact_pairs;
	part_graph_ = &_part_graph; // the part graph of the base mesh, used to get part centers and velocities
}

void TopologyDesign::Redistribute_4keys(vector<FaceCluster::ClusterInfo>& _redistributed, vector<vector<OpenMesh::EdgeHandle>>& _key_edges, RenderElements* _render, bool _debug)
{

	// -----------------------parameters-----------------------
	const int k_ring = 1; // fixed k_ring for now

	vector<vector<int>> joint_directions(key_contact_pairs_->size(), vector<int>(2)); // direction of the joints
	for (int iContact = 0; iContact < key_contact_pairs_->size(); ++iContact)
	{
		const array<int, 2>& contact_pair = key_contact_pairs_->at(iContact);
		int part_id1 = contact_pair[0];
		int part_id2 = contact_pair[1];
		int smaller_part_id = std::min(part_id1, part_id2);
		int larger_part_id = std::max(part_id1, part_id2);
		joint_directions[iContact][0] = smaller_part_id;
		joint_directions[iContact][1] = larger_part_id;
	}
	// -----------------------parameters-----------------------

	// redistribute key contact pair 1 ring faces one by one
	_redistributed = *original_face_cluster_;
	vector<FaceCluster::ClusterInfo>& face_clusters_redistributed = _redistributed;
	_key_edges.clear();

	// ================================= remesh TODO =================================
	// it is possible that a vertex does not have feasible neighbor edge on one side
	// we add one edge to the vertex so that it has the edge 
	// ================================= remesh =================================

	for (int iContact = 0; iContact < key_contact_pairs_->size(); ++iContact)
	{
		const array<int, 2>& contact_pair = key_contact_pairs_->at(iContact);
		int part_id1 = contact_pair[0];
		int part_id2 = contact_pair[1];
		int smaller_part_id = std::min(part_id1, part_id2);
		int larger_part_id = std::max(part_id1, part_id2);

		// find contact edges and neighbor indo for this pair
		SurfaceContactInfo find_contact_edges(*base_mesh_, face_clusters_redistributed);

		// !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
		// !!!BIG NOTE!!! in contact info, part1 is smaller_part_id and part2 is larger_part_id
		// !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

		SurfaceContactInfo::ContactInfo contact_info;
		find_contact_edges.FindPairContactInfo(k_ring, smaller_part_id, larger_part_id, contact_info);

		if (contact_info.contact_edges.size() < 5)// remesh to get more contact edges
		{
			OpenPolyMesh remeshed;// split contact edges on base surface
			SplitMeshEdge split_mesh_edge(*base_mesh_);
			std::vector<FaceCluster::ClusterInfo> out;
			// this can make the contact edges at least 4
			split_mesh_edge.RedistributeRemesh(contact_pair, face_clusters_redistributed, out, remeshed);

			OpenPolyMesh remeshed2;// split contact edges on base surface
			std::vector<FaceCluster::ClusterInfo> out2;
			SplitMeshEdge split_mid_edge(remeshed);
			// this can add one edge at the middle of the contact edges, so now the contact edges are at least 5
			split_mid_edge.SplitMiddleEdge(contact_pair, out, out2, remeshed2);

			*base_mesh_ = remeshed2;// update the open_poly_mesh with the remeshed mesh
			face_clusters_redistributed = out2;
		}
		contact_info.Clear();
		find_contact_edges.FindPairContactInfo(k_ring, smaller_part_id, larger_part_id, contact_info);
		//cout << "number of contact edges: " << contact_info.contact_edges.size() << endl;
		assert(contact_info.contact_edges.size() >= 5); // at least 5 contact edges are needed to redistribute faces

		// visulaize the contact edges
		if (_render != nullptr && _debug)
		{
			for (const auto& edge : contact_info.contact_edges)
			{
				OpenMesh::HalfedgeHandle heh = edge;
				Eigen::Vector3d edge_point1(base_mesh_->point(base_mesh_->from_vertex_handle(heh))[0],
					base_mesh_->point(base_mesh_->from_vertex_handle(heh))[1],
					base_mesh_->point(base_mesh_->from_vertex_handle(heh))[2]);
				Eigen::Vector3d edge_point2(base_mesh_->point(base_mesh_->to_vertex_handle(heh))[0],
					base_mesh_->point(base_mesh_->to_vertex_handle(heh))[1],
					base_mesh_->point(base_mesh_->to_vertex_handle(heh))[2]);
				Eigen::Vector3d color(1.0, 0.0, 0.0); // red color for contact edges
				_render->AddEdge(edge_point1, edge_point2, color);
			}
		}

		// ------------------------------------------------------------------------------------------
		// allow to select the two edges on each side of the contact edge
		// ------------------------------------------------------------------------------------------
		// edges that cannot be taken: the contact edges, and the neighbor edges of two end vertices of the contact polyline
		// build some datastructure to store the edges that cannot be taken, when we choose edges for redistribution, detect if the edge is in this datastructure
		unordered_set<OpenMesh::EdgeHandle> forbidden_edges;
		// Add contact edges to forbidden edges  
		for (const auto& edge : contact_info.contact_edges)
		{
			forbidden_edges.insert(base_mesh_->edge_handle(edge));
		}
		vector<OpenMesh::VertexHandle> end_vertices{ base_mesh_->from_vertex_handle(contact_info.contact_edges[0]), base_mesh_->to_vertex_handle(contact_info.contact_edges.back()) };
		// from all the outgoing edges of the end vertices, add them to forbidden edges, it doesn't matter if the edge is in other unrelated parts
		vector<OpenMesh::SmartHalfedgeHandle> added_heh;
		added_heh.reserve(4);
		for (const auto& vertex : end_vertices)
		{
			for (const auto& heh : base_mesh_->voh_range(vertex)) // vertex outgoing halfedges
			{
				// add this heh if the end vertex is 1 ring vertex
				// this finds the boundary 1 ring vertices
				const vector<OpenMesh::VertexHandle>& ring1_v = contact_info.k_ring_vertices[0];
				if (std::find(ring1_v.begin(), ring1_v.end(), base_mesh_->to_vertex_handle(heh)) != ring1_v.end())
				{
					forbidden_edges.insert(base_mesh_->edge_handle(heh));
					added_heh.push_back(heh);
				}
			}
		}
		assert(added_heh.size() == 4); // 2 edges for each end vertex
		// also add the neighbor edges of the end vertices of added_heh
		// this is to prevent choosing an edge that is connected to the boundary 1 ring vertex
		for (const auto& heh : added_heh)
		{
			OpenMesh::VertexHandle to_v = base_mesh_->to_vertex_handle(heh);
			for (const auto& heh2 : base_mesh_->voh_range(to_v)) // vertex outgoing halfedges
			{
				forbidden_edges.insert(base_mesh_->edge_handle(heh2));
			}
		}

		vector<OpenMesh::VertexHandle> contact_vertices; // without the end vertices, the contact vertices are the vertices on the contact edges except the end vertices
		vector<vector<OpenMesh::EdgeHandle>> neighbor_edges_part1; // neighbor edges for each contact vertex (includes possible forbiden edges)
		vector<vector<OpenMesh::EdgeHandle>> neighbor_edges_part2;
		for (int iEdge = 1; iEdge < contact_info.contact_edges.size(); ++iEdge) // skip the first and last edge
		{
			OpenMesh::VertexHandle current_v = base_mesh_->from_vertex_handle(contact_info.contact_edges[iEdge]);
			contact_vertices.push_back(current_v);

			vector<OpenMesh::EdgeHandle> neighbor_edges_current_v_part1; // neighbor edges for the current vertex in part 1
			for (int i = 0; i < contact_info.k_ring_edges_part1[0].size(); ++i)
			{
				// edge end vertices
				const auto& halfedge0 = base_mesh_->halfedge_handle(contact_info.k_ring_edges_part1[0][i], 0);
				OpenMesh::VertexHandle v1 = base_mesh_->from_vertex_handle(halfedge0);
				OpenMesh::VertexHandle v2 = base_mesh_->to_vertex_handle(halfedge0);
				// check if current vertex is one of the end vertices
				if (v1 == current_v || v2 == current_v) // if the current vertex is one of the end vertices
				{
					neighbor_edges_current_v_part1.push_back(contact_info.k_ring_edges_part1[0][i]);
				}
			}
			vector<OpenMesh::EdgeHandle> neighbor_edges_current_v_part2; // neighbor edges for the current vertex in part 2
			for (int i = 0; i < contact_info.k_ring_edges_part2[0].size(); ++i)
			{
				// edge end vertices
				const auto& halfedge0 = base_mesh_->halfedge_handle(contact_info.k_ring_edges_part2[0][i], 0);
				OpenMesh::VertexHandle v1 = base_mesh_->from_vertex_handle(halfedge0);
				OpenMesh::VertexHandle v2 = base_mesh_->to_vertex_handle(halfedge0);
				// check if current vertex is one of the end vertices
				if (v1 == current_v || v2 == current_v) // if the current vertex is one of the end vertices
				{
					neighbor_edges_current_v_part2.push_back(contact_info.k_ring_edges_part2[0][i]);
				}
			}

			neighbor_edges_part1.push_back(neighbor_edges_current_v_part1);
			neighbor_edges_part2.push_back(neighbor_edges_current_v_part2);
		}

		int num_contact_edges = contact_info.contact_edges.size();
		vector<int> selecte_vertices_ids(4);// this index suits contact_vertices
		SelectVertices_4keys(num_contact_edges, selecte_vertices_ids);
		// print the selected vertex ids
		if (_debug)
		{
			cout << "selected vertex ids: ";
			for (int i = 0; i < selecte_vertices_ids.size(); ++i)
			{
				int index = selecte_vertices_ids[i];
				const auto& vertex = contact_vertices[index];
				cout << vertex.idx() << " ";
			}
			cout << endl;
		}

	//	// for each vertex, find the optimal choice of two edges, 
	//	// give each vertex a measure (sum of each edge measure)
	//	Eigen::Vector3d relative_velocity;
	//	part_graph_->GetRelativeVelocity(smaller_part_id, larger_part_id, relative_velocity);
	//	vector<OpenMesh::EdgeHandle> best_edges(4);
	//	const vector<int>& part_selected = joint_directions[iContact]; // part_selected[i] is for selected_vertex[2 * i + 0 or 1]
	//	for (int iJoint = 0; iJoint < 2; ++iJoint)
	//	{
	//		for (int iVertex = 0; iVertex < 2; iVertex)
	//		{
	//			int vertex_id = 2 * iJoint + iVertex;
	//			const auto& vertex = contact_vertices[selecte_vertices_ids[vertex_id]];
	//			double max_measure_part1 = -1.0;
	//			double max_measure_part2 = -1.0;

	//			if (part_selected[iJoint] == smaller_part_id)
	//			{
	//				// find the best edge for the current vertex in part 1
	//				OpenMesh::EdgeHandle best_edges_part1;
	//				FindBestEdge(forbidden_edges, relative_velocity, neighbor_edges_part1[selecte_vertices_ids[vertex_id]],
	//					best_edges_part1, max_measure_part1);
	//				best_edges[vertex_id] = best_edges_part1;

	//				if (max_measure_part1 < 0.0)
	//				{
	//					cout <<
	//				}
	//			}
	//			else
	//			{
	//				assert(part_selected[iJoint] == larger_part_id);

	//				// find the best edge for the current vertex in part 2
	//				OpenMesh::EdgeHandle best_edges_part2;
	//				FindBestEdge(forbidden_edges, relative_velocity, neighbor_edges_part2[selecte_vertices_ids[vertex_id]],
	//					best_edges_part2, max_measure_part2);
	//				best_edges[vertex_id] = best_edges_part2;

	//			}

	//		}
	//	}

	//	if (_render != nullptr && 0)
	//	{
	//		// add the edge to render
	//		Eigen::Vector3d color;// random color for every different pair of contact
	//		color << static_cast<double>(rand()) / RAND_MAX, static_cast<double>(rand()) / RAND_MAX, static_cast<double>(rand()) / RAND_MAX;
	//		for (int i = 0; i < selecte_vertices_ids.size(); ++i)
	//		{
	//			int index = selecte_vertices_ids[i];
	//			const auto& vertex = contact_vertices[index];
	//			const auto& best_edge = best_edges[i];
	//			// render the edges
	//			// convert edge to halfedge
	//			OpenMesh::HalfedgeHandle heh_part1 = base_mesh_->halfedge_handle(best_edge, 0);
	//			Eigen::Vector3d edge_point1_part1(base_mesh_->point(base_mesh_->from_vertex_handle(heh_part1))[0],
	//				base_mesh_->point(base_mesh_->from_vertex_handle(heh_part1))[1],
	//				base_mesh_->point(base_mesh_->from_vertex_handle(heh_part1))[2]);
	//			Eigen::Vector3d edge_point2_part1(base_mesh_->point(base_mesh_->to_vertex_handle(heh_part1))[0],
	//				base_mesh_->point(base_mesh_->to_vertex_handle(heh_part1))[1],
	//				base_mesh_->point(base_mesh_->to_vertex_handle(heh_part1))[2]);
	//			_render->AddEdge(edge_point1_part1, edge_point2_part1, color); // part 1 edge
	//		}
	//	}


	//	// ---------------------------------------------------------------------------------------------
	//	// redistribute faces for the top two vertices
	//	// ---------------------------------------------------------------------------------------------
	//	// Get the two selected vertices and their best edges
	//	OpenMesh::VertexHandle vtx1 = contact_vertices[selecte_vertices_ids[0]];
	//	OpenMesh::VertexHandle vtx2 = contact_vertices[selecte_vertices_ids[1]];
	//	std::vector<OpenMesh::HalfedgeHandle> contact_subpath = ExtractContactSubPath(
	//		contact_info.contact_edges, vtx1, vtx2, *base_mesh_);

	//	// Convert to edge handles for polyline_edges set
	//	// add the selected edges
	//	_key_edges.push_back({ best_edges[0], best_edges[1] });

	//	// prepare infos
	//	vector<OpenMesh::VertexHandle> selected_vertices{ vtx1, vtx2 };
	//	unordered_set<OpenMesh::EdgeHandle> contact_edges;
	//	for (const auto& edge : contact_info.contact_edges)
	//	{
	//		contact_edges.insert(base_mesh_->edge_handle(edge));
	//	}

	//	// --------------------------------------------------------------------------------
	//	// have to let part_selected[0] and part_selected[1] NOT be the same, when meet LL topology (make them on two sides) 
	//	// --------------------------------------------------------------------------------
	//	bool is_same_face_selected = false;// check if the edges are selected on the same part and the same face side 		
	//	if (part_selected[0] == part_selected[1])
	//	{
	//		// -------------------------------------------------------------------------------------------
	//		// based on the relation of two key edges, decide which side should be which part
	//		// -------------------------------------------------------------------------------------------
	//		vector<double> dot_tangent(2); // dot product between the bisector contact normal and penrose tangent
	//		vector<double> dot_normal(2); // dot product between the bisector contact normal and penrose contact normal
	//		vector<bool> is_positive_dot_tangent(2); // whether the dot product between the bisector contact normal and penrose tangent is positive
	//		vector<bool> is_positive_dot_normal(2); // whether the dot product between the bisector contact normal and penrose contact normal is positive

	//		for (int iEdge = 0; iEdge < 2; ++iEdge)
	//		{
	//			const OpenMesh::EdgeHandle& eh = _key_edges.back()[iEdge];
	//			const OpenMesh::VertexHandle& vtx = selected_vertices[iEdge];
	//			OpenMesh::HalfedgeHandle outgoing_heh = base_mesh_->halfedge_handle(eh, 0);// initialize outgoing halfedge
	//			if (base_mesh_->to_vertex_handle(outgoing_heh) == vtx) // this is not the outgoing one, reverse it
	//			{
	//				outgoing_heh = base_mesh_->opposite_halfedge_handle(outgoing_heh);
	//			}

	//			// get the bisector offset vector (negative of average of two faces normals)
	//			Eigen::Vector3d bisector_offset;
	//			OpenMesh::FaceHandle face_a = base_mesh_->face_handle(outgoing_heh);
	//			OpenMesh::FaceHandle face_b = base_mesh_->opposite_face_handle(outgoing_heh);
	//			if (!face_a.is_valid() || !face_b.is_valid()) {
	//				cout << "WARNING: RedistributeFaces::RedistributeBySwap_1Ring_TwoSides_Refined: Invalid face handle for edge " << eh.idx() << endl;
	//				continue; // skip this edge if the face handle is invalid
	//			}
	//			const auto& normal_a = base_mesh_->normal(face_a);
	//			const auto& normal_b = base_mesh_->normal(face_b);
	//			bisector_offset = -(Eigen::Vector3d(normal_a[0], normal_a[1], normal_a[2]) +
	//				Eigen::Vector3d(normal_b[0], normal_b[1], normal_b[2])).normalized();

	//			// get the bisector contact normal
	//			Eigen::Vector3d bisector_contact_normal;// point from face_b to face_a
	//			Eigen::Vector3d outgoing_heh_vector(
	//				base_mesh_->point(base_mesh_->to_vertex_handle(outgoing_heh))[0] - base_mesh_->point(base_mesh_->from_vertex_handle(outgoing_heh))[0],
	//				base_mesh_->point(base_mesh_->to_vertex_handle(outgoing_heh))[1] - base_mesh_->point(base_mesh_->from_vertex_handle(outgoing_heh))[1],
	//				base_mesh_->point(base_mesh_->to_vertex_handle(outgoing_heh))[2] - base_mesh_->point(base_mesh_->from_vertex_handle(outgoing_heh))[2]);
	//			bisector_contact_normal = outgoing_heh_vector.cross(bisector_offset).normalized();

	//			// get the penrose contact normal
	//			const Eigen::Vector3d& penrose_normal = penrose_normal_[iContact];
	//			double dot_product = bisector_contact_normal.dot(penrose_normal);
	//			dot_normal[iEdge] = dot_product;
	//			if (dot_product >= 0.0)
	//			{
	//				is_positive_dot_normal[iEdge] = true;
	//			}
	//			else
	//			{
	//				is_positive_dot_normal[iEdge] = false;
	//			}

	//			// get the penrose tangent
	//			const Eigen::Vector3d& penrose_tangent = penrose_tangent_[iContact];
	//			double dot_product_tangent = bisector_contact_normal.dot(penrose_tangent);
	//			dot_tangent[iEdge] = dot_product_tangent;
	//			if (dot_product_tangent >= 0.0)
	//			{
	//				is_positive_dot_tangent[iEdge] = true;
	//			}
	//			else
	//			{
	//				is_positive_dot_tangent[iEdge] = false;
	//			}
	//		}

	//		// if (bisector contact normal oreinted correctly)  
	//		//		//face_b to face_a should be part_id1 to part_id2
	//		//		if (part_selected == part_id1)
	//		//			*face_a* is the one that should be changed from the part_selected to the other part(part_id2)
	//		//		else if (part_selected == part_id2)
	//		//			*face_b* is the one that should be changed from the part_selected to the other part(part_id1)
	//		// else (bisector contact normal oreinted incorrectly)
	//		//		//face_b to face_a should be part_id2 to part_id1
	//		//		if (part_selected == part_id1)
	//		//			*face_b* is the one that should be changed from the part_selected to the other part(part_id2)
	//		//      else if (part_selected == part_id2)
	//		//			*face_a* is the one that should be changed from the part_selected to the other part(part_id1)		

	//		// face_a is selected means that face_a is the one that should be changed from the part_selected to the other part
	//		vector<bool> is_face_a_selected(2);
	//		double dot_normal_divide_dot_tangent_1 = dot_normal[0] / dot_tangent[0];
	//		double dot_normal_divide_dot_tangent_2 = dot_normal[1] / dot_tangent[1];
	//		if (dot_normal_divide_dot_tangent_1 >= dot_normal_divide_dot_tangent_2)
	//		{
	//			// the bisector contact normal of edge 1 should be oriented such that its dot_tangent is positive
	//			if (is_positive_dot_tangent[0] == true)
	//			{
	//				// the bisector contact normal of edge 1 is already oriented correctly, i.e. face_b to face_a is part1 to part2
	//				if (part_selected[0] == part_id1)
	//				{
	//					is_face_a_selected[0] = true;
	//				}
	//				else
	//				{
	//					is_face_a_selected[0] = false;
	//				}
	//			}
	//			else
	//			{
	//				// the bisector contact normal of edge 1 is oriented incorrectly, i.e. face_b to face_a is part2 to part1
	//				if (part_selected[0] == part_id1)
	//				{
	//					is_face_a_selected[0] = false;
	//				}
	//				else
	//				{
	//					is_face_a_selected[0] = true;
	//				}
	//			}

	//			// the bisector contact normal of edge 2 should be oriented such that its dot_tangent is negative
	//			if (is_positive_dot_tangent[1] == false)
	//			{
	//				// the bisector contact normal of edge 2 is already oriented correctly, i.e. face_b to face_a is part1 to part2
	//				if (part_selected[1] == part_id1)
	//				{
	//					is_face_a_selected[1] = true;
	//				}
	//				else
	//				{
	//					is_face_a_selected[1] = false;
	//				}
	//			}
	//			else
	//			{
	//				// the bisector contact normal of edge 2 is oriented incorrectly, i.e. face_b to face_a is part2 to part1
	//				if (part_selected[1] == part_id1)
	//				{
	//					is_face_a_selected[1] = false;
	//				}
	//				else
	//				{
	//					is_face_a_selected[1] = true;
	//				}
	//			}
	//		}
	//		else
	//		{
	//			// the bisector contact normal of edge 1 should be oriented such that its dot_tangent is negative
	//			if (is_positive_dot_tangent[0] == false)
	//			{
	//				// the bisector contact normal of edge 1 is already oriented correctly, i.e. face_b to face_a is part1 to part2
	//				if (part_selected[0] == part_id1)
	//				{
	//					is_face_a_selected[0] = true;
	//				}
	//				else
	//				{
	//					is_face_a_selected[0] = false;
	//				}
	//			}
	//			else
	//			{
	//				// the bisector contact normal of edge 1 is oriented incorrectly, i.e. face_b to face_a is part2 to part1
	//				if (part_selected[0] == part_id1)
	//				{
	//					is_face_a_selected[0] = false;
	//				}
	//				else
	//				{
	//					is_face_a_selected[0] = true;
	//				}
	//			}

	//			// the bisector contact normal of edge 2 should be oriented such that its dot_tangent is positive
	//			if (is_positive_dot_tangent[1] == true)
	//			{
	//				// the bisector contact normal of edge 2 is already oriented correctly, i.e. face_b to face_a is part1 to part2
	//				if (part_selected[1] == part_id1)
	//				{
	//					is_face_a_selected[1] = true;
	//				}
	//				else
	//				{
	//					is_face_a_selected[1] = false;
	//				}
	//			}
	//			else
	//			{
	//				// the bisector contact normal of edge 2 is oriented incorrectly, i.e. face_b to face_a is part2 to part1
	//				if (part_selected[1] == part_id1)
	//				{
	//					is_face_a_selected[1] = false;
	//				}
	//				else
	//				{
	//					is_face_a_selected[1] = true;
	//				}
	//			}


	//		}


	//		if (is_face_a_selected[0] == is_face_a_selected[1]) // both edges are selected on the same face side
	//		{
	//			is_same_face_selected = true;
	//		}
	//	}
	//	if (is_same_face_selected == true)
	//	{
	//		//let part_selected[0] and part_selected[1] NOT be the same
	//		best_edges[0] = best_edges_other_part[0];
	//		part_selected[0] = part_selected_other_part[0]; // swap the part selected
	//		_key_edges.back()[0] = best_edges[0]; // update the key edges

	//		if (best_edges_other_part[0].is_valid() == false)
	//		{
	//			cout << "ERROR!!!!!!!!!!!!!!!!!! RedistributeFaces::RedistributeBySwap_1Ring_TwoSides_Refined: We want to switch side, but best_edges_other_part[0] is not valid!" << endl;
	//		}
	//	}

	//	// -------------------------------------------------------------------------------------------
	//	// based on the relation of two key edges, decide which side should be which part
	//	// -------------------------------------------------------------------------------------------

	//	vector<double> dot_tangent(2); // dot product between the bisector contact normal and penrose tangent
	//	vector<double> dot_normal(2); // dot product between the bisector contact normal and penrose contact normal
	//	vector<bool> is_positive_dot_tangent(2); // whether the dot product between the bisector contact normal and penrose tangent is positive
	//	vector<bool> is_positive_dot_normal(2); // whether the dot product between the bisector contact normal and penrose contact normal is positive
	//	for (int iEdge = 0; iEdge < 2; ++iEdge)
	//	{
	//		const OpenMesh::EdgeHandle& eh = _key_edges.back()[iEdge];
	//		const OpenMesh::VertexHandle& vtx = selected_vertices[iEdge];
	//		OpenMesh::HalfedgeHandle outgoing_heh = base_mesh_->halfedge_handle(eh, 0);// initialize outgoing halfedge
	//		if (base_mesh_->to_vertex_handle(outgoing_heh) == vtx) // this is not the outgoing one, reverse it
	//		{
	//			outgoing_heh = base_mesh_->opposite_halfedge_handle(outgoing_heh);
	//		}

	//		// get the bisector offset vector (negative of average of two faces normals)
	//		Eigen::Vector3d bisector_offset;
	//		OpenMesh::FaceHandle face_a = base_mesh_->face_handle(outgoing_heh);
	//		OpenMesh::FaceHandle face_b = base_mesh_->opposite_face_handle(outgoing_heh);
	//		if (!face_a.is_valid() || !face_b.is_valid()) {
	//			cout << "WARNING: RedistributeFaces::RedistributeBySwap_1Ring_TwoSides_Refined: Invalid face handle for edge " << eh.idx() << endl;
	//			continue; // skip this edge if the face handle is invalid
	//		}
	//		const auto& normal_a = base_mesh_->normal(face_a);
	//		const auto& normal_b = base_mesh_->normal(face_b);
	//		bisector_offset = -(Eigen::Vector3d(normal_a[0], normal_a[1], normal_a[2]) +
	//			Eigen::Vector3d(normal_b[0], normal_b[1], normal_b[2])).normalized();

	//		// get the bisector contact normal
	//		Eigen::Vector3d bisector_contact_normal;// point from face_b to face_a
	//		Eigen::Vector3d outgoing_heh_vector(
	//			base_mesh_->point(base_mesh_->to_vertex_handle(outgoing_heh))[0] - base_mesh_->point(base_mesh_->from_vertex_handle(outgoing_heh))[0],
	//			base_mesh_->point(base_mesh_->to_vertex_handle(outgoing_heh))[1] - base_mesh_->point(base_mesh_->from_vertex_handle(outgoing_heh))[1],
	//			base_mesh_->point(base_mesh_->to_vertex_handle(outgoing_heh))[2] - base_mesh_->point(base_mesh_->from_vertex_handle(outgoing_heh))[2]);
	//		bisector_contact_normal = outgoing_heh_vector.cross(bisector_offset).normalized();

	//		// get the penrose contact normal
	//		const Eigen::Vector3d& penrose_normal = penrose_normal_[iContact];
	//		double dot_product = bisector_contact_normal.dot(penrose_normal);
	//		dot_normal[iEdge] = dot_product;
	//		if (dot_product >= 0.0)
	//		{
	//			is_positive_dot_normal[iEdge] = true;
	//		}
	//		else
	//		{
	//			is_positive_dot_normal[iEdge] = false;
	//		}

	//		// get the penrose tangent
	//		const Eigen::Vector3d& penrose_tangent = penrose_tangent_[iContact];
	//		double dot_product_tangent = bisector_contact_normal.dot(penrose_tangent);
	//		dot_tangent[iEdge] = dot_product_tangent;
	//		if (dot_product_tangent >= 0.0)
	//		{
	//			is_positive_dot_tangent[iEdge] = true;
	//		}
	//		else
	//		{
	//			is_positive_dot_tangent[iEdge] = false;
	//		}
	//	}

	//	// if (bisector contact normal oreinted correctly)  
	//	//		//face_b to face_a should be part_id1 to part_id2
	//	//		if (part_selected == part_id1)
	//	//			*face_a* is the one that should be changed from the part_selected to the other part(part_id2)
	//	//		else if (part_selected == part_id2)
	//	//			*face_b* is the one that should be changed from the part_selected to the other part(part_id1)
	//	// else (bisector contact normal oreinted incorrectly)
	//	//		//face_b to face_a should be part_id2 to part_id1
	//	//		if (part_selected == part_id1)
	//	//			*face_b* is the one that should be changed from the part_selected to the other part(part_id2)
	//	//      else if (part_selected == part_id2)
	//	//			*face_a* is the one that should be changed from the part_selected to the other part(part_id1)		

	//	// face_a is selected means that face_a is the one that should be changed from the part_selected to the other part
	//	vector<bool> is_face_a_selected(2);
	//	double dot_normal_divide_dot_tangent_1 = dot_normal[0] / dot_tangent[0];
	//	double dot_normal_divide_dot_tangent_2 = dot_normal[1] / dot_tangent[1];
	//	if (dot_normal_divide_dot_tangent_1 >= dot_normal_divide_dot_tangent_2)
	//	{
	//		// the bisector contact normal of edge 1 should be oriented such that its dot_tangent is positive
	//		if (is_positive_dot_tangent[0] == true)
	//		{
	//			// the bisector contact normal of edge 1 is already oriented correctly, i.e. face_b to face_a is part1 to part2
	//			if (part_selected[0] == part_id1)
	//			{
	//				is_face_a_selected[0] = true;
	//			}
	//			else
	//			{
	//				is_face_a_selected[0] = false;
	//			}
	//		}
	//		else
	//		{
	//			// the bisector contact normal of edge 1 is oriented incorrectly, i.e. face_b to face_a is part2 to part1
	//			if (part_selected[0] == part_id1)
	//			{
	//				is_face_a_selected[0] = false;
	//			}
	//			else
	//			{
	//				is_face_a_selected[0] = true;
	//			}
	//		}

	//		// the bisector contact normal of edge 2 should be oriented such that its dot_tangent is negative
	//		if (is_positive_dot_tangent[1] == false)
	//		{
	//			// the bisector contact normal of edge 2 is already oriented correctly, i.e. face_b to face_a is part1 to part2
	//			if (part_selected[1] == part_id1)
	//			{
	//				is_face_a_selected[1] = true;
	//			}
	//			else
	//			{
	//				is_face_a_selected[1] = false;
	//			}
	//		}
	//		else
	//		{
	//			// the bisector contact normal of edge 2 is oriented incorrectly, i.e. face_b to face_a is part2 to part1
	//			if (part_selected[1] == part_id1)
	//			{
	//				is_face_a_selected[1] = false;
	//			}
	//			else
	//			{
	//				is_face_a_selected[1] = true;
	//			}
	//		}
	//	}
	//	else
	//	{
	//		// the bisector contact normal of edge 1 should be oriented such that its dot_tangent is negative
	//		if (is_positive_dot_tangent[0] == false)
	//		{
	//			// the bisector contact normal of edge 1 is already oriented correctly, i.e. face_b to face_a is part1 to part2
	//			if (part_selected[0] == part_id1)
	//			{
	//				is_face_a_selected[0] = true;
	//			}
	//			else
	//			{
	//				is_face_a_selected[0] = false;
	//			}
	//		}
	//		else
	//		{
	//			// the bisector contact normal of edge 1 is oriented incorrectly, i.e. face_b to face_a is part2 to part1
	//			if (part_selected[0] == part_id1)
	//			{
	//				is_face_a_selected[0] = false;
	//			}
	//			else
	//			{
	//				is_face_a_selected[0] = true;
	//			}
	//		}

	//		// the bisector contact normal of edge 2 should be oriented such that its dot_tangent is positive
	//		if (is_positive_dot_tangent[1] == true)
	//		{
	//			// the bisector contact normal of edge 2 is already oriented correctly, i.e. face_b to face_a is part1 to part2
	//			if (part_selected[1] == part_id1)
	//			{
	//				is_face_a_selected[1] = true;
	//			}
	//			else
	//			{
	//				is_face_a_selected[1] = false;
	//			}
	//		}
	//		else
	//		{
	//			// the bisector contact normal of edge 2 is oriented incorrectly, i.e. face_b to face_a is part2 to part1
	//			if (part_selected[1] == part_id1)
	//			{
	//				is_face_a_selected[1] = false;
	//			}
	//			else
	//			{
	//				is_face_a_selected[1] = true;
	//			}
	//		}
	//	}

	//	if (dot_normal_divide_dot_tangent_1 >= dot_normal_divide_dot_tangent_2)
	//	{
	//		_constraint1_greater_index[iContact] = 0;
	//	}
	//	else
	//	{
	//		_constraint1_greater_index[iContact] = 1;
	//	}

	//	for (int iEdge = 0; iEdge < 2; ++iEdge)
	//	{
	//		// -------------------------------------------------------------------------------------------
	//		// redistribute faces (fill faces_part)
	//		// -------------------------------------------------------------------------------------------
	//		std::unordered_set<int> faces_part;// this is to store the faces that will be put from part_selected to the other part

	//		const OpenMesh::EdgeHandle& eh = _key_edges.back()[iEdge];
	//		const OpenMesh::VertexHandle& vtx = selected_vertices[iEdge];
	//		OpenMesh::HalfedgeHandle outgoing_heh = base_mesh_->halfedge_handle(eh, 0);// initialize outgoing halfedge
	//		if (base_mesh_->to_vertex_handle(outgoing_heh) == vtx) // this is not the outgoing one, reverse it
	//		{
	//			outgoing_heh = base_mesh_->opposite_halfedge_handle(outgoing_heh);
	//		}
	//		OpenMesh::FaceHandle face_a = base_mesh_->face_handle(outgoing_heh);
	//		OpenMesh::FaceHandle face_b = base_mesh_->opposite_face_handle(outgoing_heh);
	//		if (is_face_a_selected[iEdge])
	//		{
	//			// face_a is the one that should be changed from the part_selected to the other part
	//			// start from outgoing_heh,
	//			// iterate outgoing halfedges of vertex vtx counterclockwise, 
	//			// set the adjacent faces to faces_part, until we reach the contact edges

	//			OpenMesh::HalfedgeHandle heh = outgoing_heh;
	//			assert(base_mesh_->face_handle(heh) == face_a);
	//			while (std::find(contact_edges.begin(), contact_edges.end(), base_mesh_->edge_handle(heh)) == contact_edges.end())
	//			{
	//				OpenMesh::FaceHandle current_face = base_mesh_->face_handle(heh);
	//				if (current_face.is_valid()) // if the face is valid
	//				{
	//					faces_part.insert(current_face.idx()); // add the face to faces_part
	//				}
	//				else
	//				{
	//					break;
	//				}
	//				// move to the next halfedge in a smart way
	//				OpenMesh::HalfedgeHandle previous_heh = base_mesh_->prev_halfedge_handle(heh);
	//				OpenMesh::HalfedgeHandle counterclockwise_heh = base_mesh_->opposite_halfedge_handle(previous_heh);
	//				heh = counterclockwise_heh;
	//			}

	//		}
	//		else
	//		{
	//			// face_b to face_a should be part_id2 to part_id1
	//			// iterate incoming heh clockwise!

	//			OpenMesh::HalfedgeHandle incoming_heh = base_mesh_->opposite_halfedge_handle(outgoing_heh);
	//			assert(base_mesh_->face_handle(incoming_heh) == face_b);
	//			while (std::find(contact_edges.begin(), contact_edges.end(), base_mesh_->edge_handle(incoming_heh)) == contact_edges.end())
	//			{
	//				OpenMesh::FaceHandle current_face = base_mesh_->face_handle(incoming_heh);
	//				if (current_face.is_valid()) // if the face is valid
	//				{
	//					faces_part.insert(current_face.idx()); // add the face to faces_part
	//				}
	//				else
	//				{
	//					break;
	//				}
	//				// move to the next halfedge in a smart way
	//				OpenMesh::HalfedgeHandle next_heh = base_mesh_->next_halfedge_handle(incoming_heh);
	//				OpenMesh::HalfedgeHandle clockwise_heh = base_mesh_->opposite_halfedge_handle(next_heh);
	//				incoming_heh = clockwise_heh;
	//			}

	//		}

	//		// --------------------------------------------------------------------------------------
	//		// Relabel faces in face_clusters_redistributed
	//		// --------------------------------------------------------------------------------------

	//		int num_parts = face_clusters_redistributed.size();
	//		std::unordered_map<int, int> part_to_cluster_map;
	//		for (int iCluster = 0; iCluster < num_parts; ++iCluster)
	//		{
	//			const auto& cluster = face_clusters_redistributed[iCluster];
	//			if (cluster.face_ids_.size() != 1) {
	//				cout << "!!!!!!!!!!!!!!!!!!ERROR!!!!!!!!!!!!!: RedistributeFaces::Redistribute_1Ring: face_ids_ size is not 1!" << endl;
	//				continue;
	//			}
	//			int part_id = cluster.space_ids_[0];
	//			part_to_cluster_map[part_id] = iCluster; // map part id to cluster id
	//		}

	//		// Relabel faces 
	//		// remove all the faces_part in part_selected, add them to the other part
	//		int selected_cluster_id = part_to_cluster_map[part_selected[iEdge]];
	//		int other_part_id = (part_selected[iEdge] == smaller_part_id) ? larger_part_id : smaller_part_id; // the other part id
	//		int other_cluster_id = part_to_cluster_map[other_part_id]; // the other cluster id
	//		vector<int>& faces_selected = face_clusters_redistributed[selected_cluster_id].face_ids_[0];
	//		vector<int>& faces_other = face_clusters_redistributed[other_cluster_id].face_ids_[0];


	//		//cout << "On contact pair " << smaller_part_id << " - " << larger_part_id
	//		//	<< ", selected cluster id: " << selected_cluster_id
	//		//	<< ", other cluster id: " << other_cluster_id
	//		//	<< ", faces_selected size: " << faces_selected.size()
	//		//	<< ", faces_other size: " << faces_other.size() << endl;
	//		// add the faces_part to the other part
	//		for (const auto& f : faces_part)
	//		{
	//			if (std::find(faces_other.begin(), faces_other.end(), f) == faces_other.end()) // if the face is not already in faces1
	//			{
	//				faces_other.push_back(f); // add the face to faces_other
	//				//cout << "================add face " << f << " to other part " << other_part_id << endl;
	//			}
	//		}
	//		// remove all the faces_part in face_clusters_redistributed[cluster_id1].face_ids_[0]
	//		// std::remove_if reorders faces_selected so that all elements not found in faces_part stay at the beginning.
	//		// The lambda[&](int val) checks if val exists in faces_part by using unordered_set::count.
	//		//	erase() trims off the trailing, now - unused portion of the vector.
	//		for (const auto& f : faces_part) {
	//			cout << f << " ";
	//		}
	//		faces_selected.erase(
	//			std::remove_if(faces_selected.begin(), faces_selected.end(),
	//				[&](int val) { return faces_part.count(val) > 0; }),
	//			faces_selected.end());
	//		cout << endl;
	//	}
	}
}

double TopologyDesign::EdgeMeasure(const Eigen::Vector3d& _edge_point1, const Eigen::Vector3d& _edge_point2, const Eigen::Vector3d& _relative_velocity) const
{
	// measeure how parallel is the edge to the relative velocity vector
	Eigen::Vector3d edge_vector = _edge_point2 - _edge_point1;
	double edge_length = edge_vector.norm();
	if (edge_length < 1e-6) // avoid division by zero
	{
		return -1.0;
	}
	double cos_theta = edge_vector.dot(_relative_velocity) / (edge_length * _relative_velocity.norm());
	// return the cosine of the angle between the edge and the relative velocity vector
	return abs(cos_theta); // return the cosine of the angle between the edge and the relative velocity vector

}


void TopologyDesign::FindBestEdge(const unordered_set<OpenMesh::EdgeHandle>& _forbidden_edges, const Eigen::Vector3d& _relative_velocity,
	const vector<OpenMesh::EdgeHandle>& _edges, OpenMesh::EdgeHandle& _best, double& _max_measure) const
{
	vector<double> neighbor_edge_measures; // measures of the edges connected to the current vertex
	for (const auto& iEdge : _edges) // vertex outgoing halfedges
	{
		if (_forbidden_edges.find(iEdge) == _forbidden_edges.end()) // if the edge is not forbidden
		{
			OpenMesh::HalfedgeHandle heh = base_mesh_->halfedge_handle(iEdge, 0); // get the halfedge handle
			auto edge_point1 = base_mesh_->point(base_mesh_->from_vertex_handle(heh));
			auto edge_point2 = base_mesh_->point(base_mesh_->to_vertex_handle(heh));
			// convert point to eigen
			Eigen::Vector3d edge_point1_eigen(edge_point1[0], edge_point1[1], edge_point1[2]);
			Eigen::Vector3d edge_point2_eigen(edge_point2[0], edge_point2[1], edge_point2[2]);
			double measure = EdgeMeasure(edge_point1_eigen, edge_point2_eigen, _relative_velocity);
			neighbor_edge_measures.push_back(measure);
		}
		else
		{
			neighbor_edge_measures.push_back(-1.0); // if the edge is forbidden, set measure to -1
		}
	}
	// find the maximum measure and edge handle of the neighbor edges
	_max_measure = -1.0;
	for (int i = 0; i < neighbor_edge_measures.size(); ++i)
	{
		if (neighbor_edge_measures[i] > _max_measure)
		{
			_max_measure = neighbor_edge_measures[i];
			_best = _edges[i];
		}
	}
	if (_max_measure < 0.0)
	{
		cout << "WARNING: TopologyDesign::FindBestEdge: no valid neighbor edge found for vertex " << endl;

		//// print size of edges
		//cout << "Number of neighbor edges: " << _edges.size() << endl;
		//// print the neighbor edges and their measures

		//for (int i = 0; i < neighbor_edge_measures.size(); ++i)
		//{
		//	cout << "Edge " << _edges[i].idx() << ": measure = " << neighbor_edge_measures[i] << endl;
		//}
	}
}


void TopologyDesign::SelectVertices_4keys(int _num_contact_edges, vector<int>& _selecte_vertices_ids) const
{
	// the algorithm to select vertices of the two joints
	// we want to make the empty edges, and joint edges, and left/right edges all have roughly similar number of edges

	assert(_num_contact_edges >= 5); // at least 4 contact edges are needed to add 2 joints
	_selecte_vertices_ids.resize(4); // resize to 4, we will select two vertices
	int num_contact_vertices = _num_contact_edges - 1; // contact vertices are the vertices on the contact edges except the end vertices
	vector<int> segment_edges_counts = { 1, 1, 1, 1, _num_contact_edges - 4};
	int& num_left_edges = segment_edges_counts[0];
	int& num_first_joint_edges = segment_edges_counts[1];
	int& num_mid_edges = segment_edges_counts[2];
	int& num_second_joint_edges = segment_edges_counts[3];
	int& num_right_edges = segment_edges_counts[4];
	// we add from the bank(num_right_edges) to the other segments until num_right_edges is equal to one of the other segments
	while (num_right_edges > num_left_edges && num_right_edges > num_first_joint_edges &&
		num_right_edges > num_mid_edges && num_right_edges > num_second_joint_edges)
	{
		// find the segment with the minimum number of edges
		int min_segment_index = 0;
		int min_segment_value = segment_edges_counts[0];
		for (int i = 1; i < segment_edges_counts.size() - 1; ++i) // exclude the last segment (bank)
		{
			if (segment_edges_counts[i] < min_segment_value)
			{
				min_segment_value = segment_edges_counts[i];
				min_segment_index = i;
			}
		}
		// add one edge from the bank to the selected segment
		segment_edges_counts[min_segment_index]++;
		num_right_edges--;
	}
	// now the selected vertices are the joint vertices
	_selecte_vertices_ids[0] = num_left_edges; // first joint vertex
	_selecte_vertices_ids[1] = num_left_edges + num_first_joint_edges; // second joint vertex
	_selecte_vertices_ids[2] = num_left_edges + num_first_joint_edges + num_mid_edges; // third joint vertex
	_selecte_vertices_ids[3] = num_left_edges + num_first_joint_edges + num_mid_edges + num_second_joint_edges; // fourth joint vertex

	// now because we want the _selecte_vertices_ids to be the index excluding the two end vertices, we need to minus 1 from each index
	for (int i = 0; i < _selecte_vertices_ids.size(); ++i)
	{
		_selecte_vertices_ids[i] -= 1;
	}
}
