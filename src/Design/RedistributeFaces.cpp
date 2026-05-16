#include "RedistributeFaces.h"
#include "SurfaceContactInfo.h"
#include "SplitMeshEdge.h"

#include <algorithm>
#include <queue>
#include <unordered_set>
using std::cout;
using std::endl;

std::vector<OpenMesh::HalfedgeHandle> ExtractContactSubPath(
	const std::vector<OpenMesh::HalfedgeHandle>& contact_edges,
	OpenMesh::VertexHandle vtx1,
	OpenMesh::VertexHandle vtx2,
	const OpenPolyMesh& mesh)
{
	// Find indices of vtx1 and vtx2 in the contact edge sequence
	int idx1 = -1, idx2 = -1;
	for (int i = 0; i < contact_edges.size(); ++i) {
		auto from_v = mesh.from_vertex_handle(contact_edges[i]);
		if (from_v == vtx1) idx1 = i;
		if (from_v == vtx2) idx2 = i;
	}
	if (idx1 == -1 || idx2 == -1) return {};

	// Ensure idx1 < idx2 for forward traversal
	if (idx1 > idx2) std::swap(idx1, idx2);

	// Extract the sub-path
	std::vector<OpenMesh::HalfedgeHandle> sub_path;
	for (int i = idx1; i < idx2; ++i) {
		sub_path.push_back(contact_edges[i]);
	}
	return sub_path;
}


// Helper: Flood fill faces from a seed, stopping at the polyline
void FloodFillFaces(
	const OpenPolyMesh& mesh,
	const std::unordered_set<int>& region_face_indices,
	const std::unordered_set<OpenMesh::EdgeHandle>& polyline_edges,
	OpenMesh::FaceHandle seed_face,
	std::unordered_set<int>& out_faces)
{
	std::queue<OpenMesh::FaceHandle> q;
	std::unordered_set<int> visited;
	q.push(seed_face);
	visited.insert(seed_face.idx());

	// 	While the queue is not empty:
	//	Pop a face handle(fh) from the queue.
	//	Add its index to out_faces.
	//	For each halfedge of this face:
	//	Get the corresponding edge handle(eh).
	//	Barrier Check : If this edge is in polyline_edges, skip it(do not cross the polyline).
	//	Get the opposite face across this halfedge(opp_fh).
	//	If the opposite face is invalid, skip it.
	//	If the opposite face is not in region_face_indices, skip it(stay within the region).
	//	If the opposite face has already been visited, skip it.
	//	Otherwise, mark the opposite face as visited and push it onto the queue.
	while (!q.empty()) {
		auto fh = q.front(); q.pop();
		out_faces.insert(fh.idx());
		for (auto fhe_it = mesh.cfh_iter(fh); fhe_it.is_valid(); ++fhe_it) {
			OpenMesh::EdgeHandle eh = mesh.edge_handle(*fhe_it);
			if (polyline_edges.count(eh)) continue; // Don't cross the polyline
			OpenMesh::FaceHandle opp_fh = mesh.opposite_face_handle(*fhe_it);
			if (!opp_fh.is_valid()) continue;
			int opp_idx = opp_fh.idx();
			if (!region_face_indices.count(opp_idx)) continue; // Stay in region
			if (visited.count(opp_idx)) continue;
			visited.insert(opp_idx);
			q.push(opp_fh);
		}
	}
}


RedistributeFaces::RedistributeFaces(OpenPolyMesh& _base_mesh, const vector<FaceCluster::ClusterInfo>& _original_face_cluster,
	const vector<array<int, 2>>& _key_contact_pairs, const PartGraph& _part_graph,
	const vector<Eigen::Vector3d>& _penrose_normal, const vector<Eigen::Vector3d>& _penrose_tangent)
{
	base_mesh_ = &_base_mesh;
	original_face_cluster_ = &_original_face_cluster;
	key_contact_pairs_ = &_key_contact_pairs;
	part_graph_ = &_part_graph; // the part graph of the base mesh, used to get part centers and velocities
	penrose_normal_ = _penrose_normal;
	penrose_tangent_ = _penrose_tangent;

}

void RedistributeFaces::RedistributeBySwap_1Ring_TwoSides_Refined(vector<FaceCluster::ClusterInfo>& _redistributed, vector<vector<OpenMesh::EdgeHandle>>& _key_edges,
	vector<int>& _constraint1_greater_index, RenderElements* _render, bool _debug)
{
	const int k_ring = 1;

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

		// find contact edges and neighbor info for this pair
		SurfaceContactInfo find_contact_edges(*base_mesh_, face_clusters_redistributed);

		// !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
		// !!!BIG NOTE!!! in contact info, part1 is smaller_part_id and part2 is larger_part_id
		// !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

		SurfaceContactInfo::ContactInfo contact_info;
		find_contact_edges.FindPairContactInfo(k_ring, smaller_part_id, larger_part_id, contact_info);

		//cout << "number of contact edges: " << contact_info.contact_edges.size() << endl;

		// visulaize the contact edges
		if (_render != nullptr && 0)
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

		// edges that cannot be taken: the contact edges and the neighbor edges of two end vertices of the contact polyline
		// build some datastructure to store the edges that cannot be taken, when we choose edges for redistribution, detect if the edge is in this datastructure
		unordered_set<OpenMesh::EdgeHandle> forbidden_edges;
		// Add contact edges to forbidden edges  
		for (const auto& edge : contact_info.contact_edges)
		{
			forbidden_edges.insert(base_mesh_->edge_handle(edge));
		}
		vector<OpenMesh::VertexHandle> end_vertices{ base_mesh_->from_vertex_handle(contact_info.contact_edges[0]), base_mesh_->to_vertex_handle(contact_info.contact_edges.back()) };
		// from all the outgoing edges of the end vertices, add them to forbidden edges, it doesn't matter if the edge is in other unrelated parts
		for (const auto& vertex : end_vertices)
		{
			for (const auto& heh : base_mesh_->voh_range(vertex)) // vertex outgoing halfedges
			{
				forbidden_edges.insert(base_mesh_->edge_handle(heh));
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

		// select the vertices around the one-third and two-thirds of the contact edges
		int num_contact_edges = contact_info.contact_edges.size();
		vector<int> selecte_vertices_ids(2);// this index suits contact_vertices
		SelectVertices(num_contact_edges, selecte_vertices_ids);
		//assert(num_contact_edges >= 4); // at least 4 contact edges are needed to redistribute faces
		//vector<int> selecte_vertices_ids(2);// this index suits contact_vertices
		//if (num_contact_edges % 2 == 0) // even
		//{
		//	int temp0 = num_contact_edges / 2;
		//	int divide_2_ceiling = (temp0 + 1) / 2;// Integer division in C++ truncates toward zero. Adding 1 to a before dividing ensures that odd values round up.
		//
		//	selecte_vertices_ids[0] = divide_2_ceiling - 1;
		//	selecte_vertices_ids[1] = contact_vertices.size() - 1 - selecte_vertices_ids[0];// the symmetric one
		//}
		//else // odd
		//{
		//	int temp0 = (num_contact_edges - 1) / 2;
		//	int divide_2_ceiling = (temp0 + 1) / 2;
		//
		//	selecte_vertices_ids[0] = divide_2_ceiling;
		//	selecte_vertices_ids[1] = contact_vertices.size() - 1 - selecte_vertices_ids[0] + 1;// the symmetric one + 1 to separate them
		//}

		// for each vertex, find the optimal choice of two edges, 
		// give each vertex a measure (sum of each edge measure)
		Eigen::Vector3d relative_velocity;
		part_graph_->GetRelativeVelocity(smaller_part_id, larger_part_id, relative_velocity);
		vector<OpenMesh::EdgeHandle> best_edges(2);
		vector<int> part_selected(2); // part_selected[i] is for selected_vertex[i]
		for (int iVertex = 0; iVertex < 2; ++iVertex)
		{
			const auto& vertex = contact_vertices[selecte_vertices_ids[iVertex]];
			double max_measure_part1 = -1.0;
			double max_measure_part2 = -1.0;

			// find the best edge for the current vertex in part 1
			OpenMesh::EdgeHandle best_edges_part1;
			FindBestEdge(forbidden_edges, relative_velocity, neighbor_edges_part1[selecte_vertices_ids[iVertex]],
				best_edges_part1, max_measure_part1);
			// find the best edge for the current vertex in part 2
			OpenMesh::EdgeHandle best_edges_part2;
			FindBestEdge(forbidden_edges, relative_velocity, neighbor_edges_part2[selecte_vertices_ids[iVertex]],
				best_edges_part2, max_measure_part2);
			if (max_measure_part1 < 0.0)
			{
				//// Todo remesh, so that best_edges_part1 is valid
				//// implement first, then convert to a function
				//std::unordered_map<int, std::vector<OpenPolyMesh::HalfedgeHandle>> subdiv_map_handle;

				//// check split_edge and insert_edge doc here 
				////  I find that insert edge automatically creates the opposite halfedge,
				//// (i.e. it split the face in half, the old face id is the other half, the new face is the new half)
				//// if I insert the opposite halfedge, it will create a boundary seam at the split edge.
				//// https://www.graphics.rwth-aachen.de/media/openmesh_static/Documentations/OpenMesh-9.0-Documentation/a02618.html#ab0b6766663c8bf454322d203fc8c6698

				//// split the edge in the remeshed mesh
				//OpenPolyMesh::EdgeHandle eh = remeshed.edge_handle(edge);
				//if (!remeshed.is_valid_handle(eh)) continue;

				//// find the middle point of the edge
				//OpenPolyMesh::HalfedgeHandle heh0 = remeshed.halfedge_handle(eh, 0);
				//OpenPolyMesh::VertexHandle v0 = remeshed.from_vertex_handle(heh0);
				//OpenPolyMesh::VertexHandle v1 = remeshed.to_vertex_handle(heh0);
				//OpenPolyMesh::Point p0 = remeshed.point(v0);
				//OpenPolyMesh::Point p1 = remeshed.point(v1);
				//OpenPolyMesh::Point mid_point = (p0 + p1) / 2.0;
				//// add a new vertex at the middle point
				//OpenPolyMesh::VertexHandle new_vh = remeshed.add_vertex(mid_point);
				//vector<OpenPolyMesh::HalfedgeHandle> two_heh = { remeshed.halfedge_handle(eh, 0), remeshed.halfedge_handle(eh, 1) };
				//vector<OpenPolyMesh::FaceHandle> two_fh = { remeshed.face_handle(two_heh[0]), remeshed.face_handle(two_heh[1]) };

				//// split the edge
				//remeshed.split_edge(eh, new_vh);
				////cout << "newly created vertex id: " << new_vh.idx() << endl;// id is n_vertices()


				//// split the face to two that contains this edge, split at the new vertex
				//for (int iHalf = 0; iHalf < two_fh.size(); ++iHalf)
				//{
				//	// get the face handle of the halfedge
				//	int orig_face_id = two_fh[iHalf].idx();// remember the original face id

				//	// split the face to two by insert two halfedges
				//	// find the halfedge of this face that has the new vertex as from vertex
				//	OpenPolyMesh::HalfedgeHandle heh_to_new_vertex;// to vertex of the halfedge is the new vertex
				//	for (auto heh_iter = remeshed.fh_begin(two_fh[iHalf]); heh_iter.is_valid(); ++heh_iter)
				//	{
				//		if (remeshed.to_vertex_handle(*heh_iter) == new_vh)
				//		{
				//			heh_to_new_vertex = *heh_iter;
				//			break;
				//		}
				//	}
				//	OpenPolyMesh::HalfedgeHandle heh_from_new_vertex;// from vertex of the halfedge is the new vertex
				//	for (auto heh_iter = remeshed.fh_begin(two_fh[iHalf]); heh_iter.is_valid(); ++heh_iter)
				//	{
				//		if (remeshed.from_vertex_handle(*heh_iter) == new_vh)
				//		{
				//			heh_from_new_vertex = *heh_iter;
				//			break;
				//		}
				//	}

				//	// the halfedge that will be connected to split the face
				//	OpenPolyMesh::HalfedgeHandle connected_heh_prev = remeshed.next_halfedge_handle(heh_from_new_vertex);
				//	OpenPolyMesh::VertexHandle connected_vh = remeshed.to_vertex_handle(connected_heh_prev);
				//	OpenPolyMesh::HalfedgeHandle connected_heh_next = remeshed.next_halfedge_handle(connected_heh_prev);

				//	// the new halfedges that will be inserted to split the face
				//	OpenPolyMesh::HalfedgeHandle new_halfedge1 = remeshed.insert_edge(heh_to_new_vertex, connected_heh_next);

				//	//OpenPolyMesh::HalfedgeHandle new_halfedge2 = remeshed.insert_edge(connected_heh_prev, heh_from_new_vertex);
				//	//cout << "nubmer of faces after insert: " << remeshed.n_faces() << endl;

				//	// store the two new faces ids // new face id is n_faces()

				//	//vector<OpenMesh::FaceHandle> two_new_fh = { remeshed.face_handle(new_halfedge1), remeshed.face_handle(new_halfedge2) };
				//	subdiv_map_handle[orig_face_id].push_back(new_halfedge1);
				//	subdiv_map_handle[orig_face_id].push_back(remeshed.opposite_halfedge_handle(new_halfedge1));


				//}

				//// ----------------------------------------------------------------------------------
				//// map the face_clusters_distributed index to the remeshed mesh
				//// ----------------------------------------------------------------------------------

				//std::unordered_map<int, std::vector<int>> subdiv_map;
				//subdiv_map.reserve(subdiv_map_handle.size());
				//for (const auto& pair : subdiv_map_handle) {
				//	subdiv_map[pair.first] = std::vector<int>(pair.second.size());
				//	for (int i = 0; i < pair.second.size(); ++i) {
				//		subdiv_map[pair.first][i] = remeshed.face_handle(pair.second[i]).idx();
				//	}
				//}

				//const OpenPolyMesh& orig_mesh = open_poly_mesh;
				//const vector<FaceCluster::ClusterInfo>& orig_clusters = face_clusters_distributed;
				//// Inline helper: build a stable ¡°signature¡± for any face by
				//// sorting its vertex©\coordinates and serializing them.
				//auto make_sig = [&](const OpenPolyMesh& mesh,
				//	OpenPolyMesh::FaceHandle fh) -> std::string
				//	{
				//		std::vector<OpenPolyMesh::Point> P;
				//		P.reserve(3);
				//		for (auto fv = mesh.cfv_begin(fh); fv.is_valid(); ++fv)
				//			P.push_back(mesh.point(*fv));
				//		std::sort(P.begin(), P.end(), [](auto& A, auto& B) {
				//			if (A[0] != B[0]) return A[0] < B[0];
				//			if (A[1] != B[1]) return A[1] < B[1];
				//			return A[2] < B[2];
				//			});
				//		std::ostringstream oss;
				//		oss << std::fixed << std::setprecision(6);
				//		for (int i = 0; i < (int)P.size(); ++i) {
				//			if (i) oss << '|';
				//			oss << P[i][0] << ',' << P[i][1] << ',' << P[i][2];
				//		}
				//		return oss.str();
				//	};

				//// 1) Build signature ¡ú remeshed©\face©\idx multimap
				//std::unordered_multimap<std::string, int> sig2f;
				//sig2f.reserve(remeshed.n_faces());
				//for (auto fh : remeshed.faces())
				//	sig2f.emplace(make_sig(remeshed, fh), fh.idx());

				//// 2) Walk original clusters and rebuild their face lists
				//std::vector<FaceCluster::ClusterInfo> out;
				//out.reserve(orig_clusters.size());

				//for (const auto& iCluster : orig_clusters) {
				//	FaceCluster::ClusterInfo cluster2;
				//	cluster2.label_ = iCluster.label_;
				//	cluster2.space_ids_ = iCluster.space_ids_;

				//	for (const auto& iRegion : iCluster.face_ids_) {
				//		std::vector<int> new_region;
				//		new_region.reserve(iRegion.size());

				//		for (int orig_f : iRegion) {
				//			// if subdivided ¡ú splice in all its new faces
				//			auto sit = subdiv_map.find(orig_f);
				//			if (sit != subdiv_map.end()) {
				//				new_region.insert(
				//					new_region.end(),
				//					sit->second.begin(),
				//					sit->second.end()
				//				);
				//				continue;
				//			}

				//			// else rematch via signature
				//			auto fh0 = orig_mesh.face_handle(orig_f);
				//			auto sig = make_sig(orig_mesh, fh0);
				//			auto range = sig2f.equal_range(sig);
				//			if (range.first == range.second) {
				//				throw std::runtime_error(
				//					"remeshClusters: can't find face " +
				//					std::to_string(orig_f)
				//				);
				//			}
				//			// pick the first matching remeshed©\face
				//			new_region.push_back(range.first->second);
				//		}

				//		cluster2.face_ids_.push_back(std::move(new_region));
				//	}

				//	out.push_back(std::move(cluster2));
				//}

				//open_poly_mesh = remeshed;// update the open_poly_mesh with the remeshed mesh
				//face_clusters_distributed = out;
			}
			else if (max_measure_part2 < 0.0)
			{

			}
		}

		if (_render != nullptr && 0)
		{
			// add the edge to render
			Eigen::Vector3d color;// random color for every different pair of contact
			color << static_cast<double>(rand()) / RAND_MAX, static_cast<double>(rand()) / RAND_MAX, static_cast<double>(rand()) / RAND_MAX;
			for (int i = 0; i < selecte_vertices_ids.size(); ++i)
			{
				int index = selecte_vertices_ids[i];
				const auto& vertex = contact_vertices[index];
				const auto& best_edge = best_edges[i];
				// render the edges
				// convert edge to halfedge
				OpenMesh::HalfedgeHandle heh_part1 = base_mesh_->halfedge_handle(best_edge, 0);
				Eigen::Vector3d edge_point1_part1(base_mesh_->point(base_mesh_->from_vertex_handle(heh_part1))[0],
					base_mesh_->point(base_mesh_->from_vertex_handle(heh_part1))[1],
					base_mesh_->point(base_mesh_->from_vertex_handle(heh_part1))[2]);
				Eigen::Vector3d edge_point2_part1(base_mesh_->point(base_mesh_->to_vertex_handle(heh_part1))[0],
					base_mesh_->point(base_mesh_->to_vertex_handle(heh_part1))[1],
					base_mesh_->point(base_mesh_->to_vertex_handle(heh_part1))[2]);
				_render->AddEdge(edge_point1_part1, edge_point2_part1, color); // part 1 edge
			}
		}

	}

	_constraint1_greater_index.clear();// initialization
	_constraint1_greater_index.resize(key_contact_pairs_->size());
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

		if (contact_info.contact_edges.size() < 4)// remesh to get more contact edges
		{
			OpenPolyMesh remeshed = *base_mesh_;// split contact edges on base surface
			SplitMeshEdge split_mesh_edge(*base_mesh_);
			std::vector<FaceCluster::ClusterInfo> out;
			split_mesh_edge.RedistributeRemesh(contact_pair, face_clusters_redistributed, out, remeshed);
			*base_mesh_ = remeshed;// update the open_poly_mesh with the remeshed mesh
			//base_mesh_->update_face_normals();

			face_clusters_redistributed = out;
		}
		contact_info.Clear();
		find_contact_edges.FindPairContactInfo(k_ring, smaller_part_id, larger_part_id, contact_info);
		//cout << "number of contact edges: " << contact_info.contact_edges.size() << endl;
		assert(contact_info.contact_edges.size() >= 4); // at least 4 contact edges are needed to redistribute faces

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
		// select the one-third and two-thirds vertices on the contact edges, should be simple and effective
		// allow to select the two edges on each side of the contact edge
		// ------------------------------------------------------------------------------------------
		// edges that cannot be taken: the contact edges and the neighbor edges of two end vertices of the contact polyline
		// build some datastructure to store the edges that cannot be taken, when we choose edges for redistribution, detect if the edge is in this datastructure
		unordered_set<OpenMesh::EdgeHandle> forbidden_edges;
		// Add contact edges to forbidden edges  
		for (const auto& edge : contact_info.contact_edges)
		{
			forbidden_edges.insert(base_mesh_->edge_handle(edge));
		}
		vector<OpenMesh::VertexHandle> end_vertices{ base_mesh_->from_vertex_handle(contact_info.contact_edges[0]), base_mesh_->to_vertex_handle(contact_info.contact_edges.back()) };
		// from all the outgoing edges of the end vertices, add them to forbidden edges, it doesn't matter if the edge is in other unrelated parts
		for (const auto& vertex : end_vertices)
		{
			for (const auto& heh : base_mesh_->voh_range(vertex)) // vertex outgoing halfedges
			{
				forbidden_edges.insert(base_mesh_->edge_handle(heh));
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

		// select the vertices around the one-third and two-thirds of the contact edges
		int num_contact_edges = contact_info.contact_edges.size();
		vector<int> selecte_vertices_ids(2);// this index suits contact_vertices
		SelectVertices(num_contact_edges, selecte_vertices_ids);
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

		//int num_contact_edges = contact_info.contact_edges.size();
		//assert(num_contact_edges >= 4); // at least 4 contact edges are needed to redistribute faces
		//vector<int> selecte_vertices_ids(2);// this index suits contact_vertices
		//if (num_contact_edges % 2 == 0) // even
		//{
		//	int temp0 = num_contact_edges / 2;
		//	int divide_2_ceiling = (temp0 + 1) / 2;// Integer division in C++ truncates toward zero. Adding 1 to a before dividing ensures that odd values round up.
		//
		//	selecte_vertices_ids[0] = divide_2_ceiling - 1;
		//	selecte_vertices_ids[1] = contact_vertices.size() - 1 - selecte_vertices_ids[0];// the symmetric one
		//}
		//else // odd
		//{
		//	int temp0 = (num_contact_edges - 1) / 2;
		//	int divide_2_ceiling = (temp0 + 1) / 2;
		//
		//	selecte_vertices_ids[0] = divide_2_ceiling;
		//	selecte_vertices_ids[1] = contact_vertices.size() - 1 - selecte_vertices_ids[0] + 1;// the symmetric one + 1 to separate them
		//}

		// for each vertex, find the optimal choice of two edges, 
		// give each vertex a measure (sum of each edge measure)
		Eigen::Vector3d relative_velocity;
		part_graph_->GetRelativeVelocity(smaller_part_id, larger_part_id, relative_velocity);
		vector<OpenMesh::EdgeHandle> best_edges(2);
		vector<OpenMesh::EdgeHandle> best_edges_other_part(2); // best edges on the other part
		vector<int> part_selected(2); // part_selected[i] is for selected_vertex[i]
		vector<int> part_selected_other_part(2); // part_selected[i] is for selected_vertex[i]
		for (int iVertex = 0; iVertex < 2; ++iVertex)
		{
			const auto& vertex = contact_vertices[selecte_vertices_ids[iVertex]];
			double max_measure_part1 = -1.0;
			double max_measure_part2 = -1.0;

			// find the best edge for the current vertex in part 1
			OpenMesh::EdgeHandle best_edges_part1;
			FindBestEdge(forbidden_edges, relative_velocity, neighbor_edges_part1[selecte_vertices_ids[iVertex]],
				best_edges_part1, max_measure_part1);
			// find the best edge for the current vertex in part 2
			OpenMesh::EdgeHandle best_edges_part2;
			FindBestEdge(forbidden_edges, relative_velocity, neighbor_edges_part2[selecte_vertices_ids[iVertex]],
				best_edges_part2, max_measure_part2);
			if (max_measure_part1 < 0.0 && max_measure_part2 < 0.0)
			{
				cout << "WARNING: RedistributeFaces::RedistributeBySwap_1Ring_TwoSides_Refined: no valid neighbor edge found for vertex " << vertex.idx() << endl;
				//continue; // skip this vertex if no valid edges found
			}
			if (max_measure_part1 >= max_measure_part2) // part 1 is selected
			{
				best_edges[iVertex] = best_edges_part1;
				part_selected[iVertex] = smaller_part_id; // part 1 is selected

				best_edges_other_part[iVertex] = best_edges_part2;
				part_selected_other_part[iVertex] = larger_part_id; // part 2 is selected
			}
			else // part 2 is selected
			{
				best_edges[iVertex] = best_edges_part2;
				part_selected[iVertex] = larger_part_id; // part 2 is selected

				best_edges_other_part[iVertex] = best_edges_part1;
				part_selected_other_part[iVertex] = smaller_part_id; // part 1 is selected
			}
		}

		if (_render != nullptr && 0)
		{
			// add the edge to render
			Eigen::Vector3d color;// random color for every different pair of contact
			color << static_cast<double>(rand()) / RAND_MAX, static_cast<double>(rand()) / RAND_MAX, static_cast<double>(rand()) / RAND_MAX;
			for (int i = 0; i < selecte_vertices_ids.size(); ++i)
			{
				int index = selecte_vertices_ids[i];
				const auto& vertex = contact_vertices[index];
				const auto& best_edge = best_edges[i];
				// render the edges
				// convert edge to halfedge
				OpenMesh::HalfedgeHandle heh_part1 = base_mesh_->halfedge_handle(best_edge, 0);
				Eigen::Vector3d edge_point1_part1(base_mesh_->point(base_mesh_->from_vertex_handle(heh_part1))[0],
					base_mesh_->point(base_mesh_->from_vertex_handle(heh_part1))[1],
					base_mesh_->point(base_mesh_->from_vertex_handle(heh_part1))[2]);
				Eigen::Vector3d edge_point2_part1(base_mesh_->point(base_mesh_->to_vertex_handle(heh_part1))[0],
					base_mesh_->point(base_mesh_->to_vertex_handle(heh_part1))[1],
					base_mesh_->point(base_mesh_->to_vertex_handle(heh_part1))[2]);
				_render->AddEdge(edge_point1_part1, edge_point2_part1, color); // part 1 edge
			}
		}


		// ---------------------------------------------------------------------------------------------
		// redistribute faces for the top two vertices
		// ---------------------------------------------------------------------------------------------
		// Get the two selected vertices and their best edges
		OpenMesh::VertexHandle vtx1 = contact_vertices[selecte_vertices_ids[0]];
		OpenMesh::VertexHandle vtx2 = contact_vertices[selecte_vertices_ids[1]];
		std::vector<OpenMesh::HalfedgeHandle> contact_subpath = ExtractContactSubPath(
			contact_info.contact_edges, vtx1, vtx2, *base_mesh_);

		// Convert to edge handles for polyline_edges set
		// add the selected edges
		_key_edges.push_back({ best_edges[0], best_edges[1] });

		// prepare infos
		vector<OpenMesh::VertexHandle> selected_vertices{ vtx1, vtx2 };
		unordered_set<OpenMesh::EdgeHandle> contact_edges;
		for (const auto& edge : contact_info.contact_edges)
		{
			contact_edges.insert(base_mesh_->edge_handle(edge));
		}

		// --------------------------------------------------------------------------------
		// have to let part_selected[0] and part_selected[1] NOT be the same, when meet LL topology (make them on two sides) 
		// --------------------------------------------------------------------------------
		bool is_same_face_selected = false;// check if the edges are selected on the same part and the same face side 		
		if (part_selected[0] == part_selected[1])
		{
			// -------------------------------------------------------------------------------------------
			// based on the relation of two key edges, decide which side should be which part
			// -------------------------------------------------------------------------------------------
			vector<double> dot_tangent(2); // dot product between the bisector contact normal and penrose tangent
			vector<double> dot_normal(2); // dot product between the bisector contact normal and penrose contact normal
			vector<bool> is_positive_dot_tangent(2); // whether the dot product between the bisector contact normal and penrose tangent is positive
			vector<bool> is_positive_dot_normal(2); // whether the dot product between the bisector contact normal and penrose contact normal is positive

			for (int iEdge = 0; iEdge < 2; ++iEdge)
			{
				const OpenMesh::EdgeHandle& eh = _key_edges.back()[iEdge];
				const OpenMesh::VertexHandle& vtx = selected_vertices[iEdge];
				OpenMesh::HalfedgeHandle outgoing_heh = base_mesh_->halfedge_handle(eh, 0);// initialize outgoing halfedge
				if (base_mesh_->to_vertex_handle(outgoing_heh) == vtx) // this is not the outgoing one, reverse it
				{
					outgoing_heh = base_mesh_->opposite_halfedge_handle(outgoing_heh);
				}

				// get the bisector offset vector (negative of average of two faces normals)
				Eigen::Vector3d bisector_offset;
				OpenMesh::FaceHandle face_a = base_mesh_->face_handle(outgoing_heh);
				OpenMesh::FaceHandle face_b = base_mesh_->opposite_face_handle(outgoing_heh);
				if (!face_a.is_valid() || !face_b.is_valid()) {
					cout << "WARNING: RedistributeFaces::RedistributeBySwap_1Ring_TwoSides_Refined: Invalid face handle for edge " << eh.idx() << endl;
					continue; // skip this edge if the face handle is invalid
				}
				const auto& normal_a = base_mesh_->normal(face_a);
				const auto& normal_b = base_mesh_->normal(face_b);
				bisector_offset = -(Eigen::Vector3d(normal_a[0], normal_a[1], normal_a[2]) +
					Eigen::Vector3d(normal_b[0], normal_b[1], normal_b[2])).normalized();

				// get the bisector contact normal
				Eigen::Vector3d bisector_contact_normal;// point from face_b to face_a
				Eigen::Vector3d outgoing_heh_vector(
					base_mesh_->point(base_mesh_->to_vertex_handle(outgoing_heh))[0] - base_mesh_->point(base_mesh_->from_vertex_handle(outgoing_heh))[0],
					base_mesh_->point(base_mesh_->to_vertex_handle(outgoing_heh))[1] - base_mesh_->point(base_mesh_->from_vertex_handle(outgoing_heh))[1],
					base_mesh_->point(base_mesh_->to_vertex_handle(outgoing_heh))[2] - base_mesh_->point(base_mesh_->from_vertex_handle(outgoing_heh))[2]);
				bisector_contact_normal = outgoing_heh_vector.cross(bisector_offset).normalized();

				// get the penrose contact normal
				const Eigen::Vector3d& penrose_normal = penrose_normal_[iContact];
				double dot_product = bisector_contact_normal.dot(penrose_normal);
				dot_normal[iEdge] = dot_product;
				if (dot_product >= 0.0)
				{
					is_positive_dot_normal[iEdge] = true;
				}
				else
				{
					is_positive_dot_normal[iEdge] = false;
				}

				// get the penrose tangent
				const Eigen::Vector3d& penrose_tangent = penrose_tangent_[iContact];
				double dot_product_tangent = bisector_contact_normal.dot(penrose_tangent);
				dot_tangent[iEdge] = dot_product_tangent;
				if (dot_product_tangent >= 0.0)
				{
					is_positive_dot_tangent[iEdge] = true;
				}
				else
				{
					is_positive_dot_tangent[iEdge] = false;
				}
			}

			// if (bisector contact normal oreinted correctly)  
			//		//face_b to face_a should be part_id1 to part_id2
			//		if (part_selected == part_id1)
			//			*face_a* is the one that should be changed from the part_selected to the other part(part_id2)
			//		else if (part_selected == part_id2)
			//			*face_b* is the one that should be changed from the part_selected to the other part(part_id1)
			// else (bisector contact normal oreinted incorrectly)
			//		//face_b to face_a should be part_id2 to part_id1
			//		if (part_selected == part_id1)
			//			*face_b* is the one that should be changed from the part_selected to the other part(part_id2)
			//      else if (part_selected == part_id2)
			//			*face_a* is the one that should be changed from the part_selected to the other part(part_id1)		

			// face_a is selected means that face_a is the one that should be changed from the part_selected to the other part
			vector<bool> is_face_a_selected(2);
			double dot_normal_divide_dot_tangent_1 = dot_normal[0] / dot_tangent[0];
			double dot_normal_divide_dot_tangent_2 = dot_normal[1] / dot_tangent[1];
			if (dot_normal_divide_dot_tangent_1 >= dot_normal_divide_dot_tangent_2)
			{
				// the bisector contact normal of edge 1 should be oriented such that its dot_tangent is positive
				if (is_positive_dot_tangent[0] == true)
				{
					// the bisector contact normal of edge 1 is already oriented correctly, i.e. face_b to face_a is part1 to part2
					if (part_selected[0] == part_id1)
					{
						is_face_a_selected[0] = true;
					}
					else
					{
						is_face_a_selected[0] = false;
					}
				}
				else
				{
					// the bisector contact normal of edge 1 is oriented incorrectly, i.e. face_b to face_a is part2 to part1
					if (part_selected[0] == part_id1)
					{
						is_face_a_selected[0] = false;
					}
					else
					{
						is_face_a_selected[0] = true;
					}
				}

				// the bisector contact normal of edge 2 should be oriented such that its dot_tangent is negative
				if (is_positive_dot_tangent[1] == false)
				{
					// the bisector contact normal of edge 2 is already oriented correctly, i.e. face_b to face_a is part1 to part2
					if (part_selected[1] == part_id1)
					{
						is_face_a_selected[1] = true;
					}
					else
					{
						is_face_a_selected[1] = false;
					}
				}
				else
				{
					// the bisector contact normal of edge 2 is oriented incorrectly, i.e. face_b to face_a is part2 to part1
					if (part_selected[1] == part_id1)
					{
						is_face_a_selected[1] = false;
					}
					else
					{
						is_face_a_selected[1] = true;
					}
				}
			}
			else
			{	
				// the bisector contact normal of edge 1 should be oriented such that its dot_tangent is negative
				if (is_positive_dot_tangent[0] == false)
				{
					// the bisector contact normal of edge 1 is already oriented correctly, i.e. face_b to face_a is part1 to part2
					if (part_selected[0] == part_id1)
					{
						is_face_a_selected[0] = true;
					}
					else
					{
						is_face_a_selected[0] = false;
					}
				}
				else
				{
					// the bisector contact normal of edge 1 is oriented incorrectly, i.e. face_b to face_a is part2 to part1
					if (part_selected[0] == part_id1)
					{
						is_face_a_selected[0] = false;
					}
					else
					{
						is_face_a_selected[0] = true;
					}
				}

				// the bisector contact normal of edge 2 should be oriented such that its dot_tangent is positive
				if (is_positive_dot_tangent[1] == true)
				{
					// the bisector contact normal of edge 2 is already oriented correctly, i.e. face_b to face_a is part1 to part2
					if (part_selected[1] == part_id1)
					{
						is_face_a_selected[1] = true;
					}
					else
					{
						is_face_a_selected[1] = false;
					}
				}
				else
				{
					// the bisector contact normal of edge 2 is oriented incorrectly, i.e. face_b to face_a is part2 to part1
					if (part_selected[1] == part_id1)
					{
						is_face_a_selected[1] = false;
					}
					else
					{
						is_face_a_selected[1] = true;
					}
				}


			}


			if (is_face_a_selected[0] == is_face_a_selected[1]) // both edges are selected on the same face side
			{
				is_same_face_selected = true;
			}
		}
		if (is_same_face_selected == true)
		{
			//let part_selected[0] and part_selected[1] NOT be the same
			best_edges[0] = best_edges_other_part[0];
			part_selected[0] = part_selected_other_part[0]; // swap the part selected
			_key_edges.back()[0] = best_edges[0]; // update the key edges

			if (best_edges_other_part[0].is_valid() == false)
			{
				cout << "ERROR!!!!!!!!!!!!!!!!!! RedistributeFaces::RedistributeBySwap_1Ring_TwoSides_Refined: We want to switch side, but best_edges_other_part[0] is not valid!" << endl;
			}
		}

		// -------------------------------------------------------------------------------------------
		// based on the relation of two key edges, decide which side should be which part
		// -------------------------------------------------------------------------------------------

		vector<double> dot_tangent(2); // dot product between the bisector contact normal and penrose tangent
		vector<double> dot_normal(2); // dot product between the bisector contact normal and penrose contact normal
		vector<bool> is_positive_dot_tangent(2); // whether the dot product between the bisector contact normal and penrose tangent is positive
		vector<bool> is_positive_dot_normal(2); // whether the dot product between the bisector contact normal and penrose contact normal is positive
		for (int iEdge = 0; iEdge < 2; ++iEdge)
		{
			const OpenMesh::EdgeHandle& eh = _key_edges.back()[iEdge];
			const OpenMesh::VertexHandle& vtx = selected_vertices[iEdge];
			OpenMesh::HalfedgeHandle outgoing_heh = base_mesh_->halfedge_handle(eh, 0);// initialize outgoing halfedge
			if (base_mesh_->to_vertex_handle(outgoing_heh) == vtx) // this is not the outgoing one, reverse it
			{
				outgoing_heh = base_mesh_->opposite_halfedge_handle(outgoing_heh);
			}

			// get the bisector offset vector (negative of average of two faces normals)
			Eigen::Vector3d bisector_offset;
			OpenMesh::FaceHandle face_a = base_mesh_->face_handle(outgoing_heh);
			OpenMesh::FaceHandle face_b = base_mesh_->opposite_face_handle(outgoing_heh);
			if (!face_a.is_valid() || !face_b.is_valid()) {
				cout << "WARNING: RedistributeFaces::RedistributeBySwap_1Ring_TwoSides_Refined: Invalid face handle for edge " << eh.idx() << endl;
				continue; // skip this edge if the face handle is invalid
			}
			const auto& normal_a = base_mesh_->normal(face_a);
			const auto& normal_b = base_mesh_->normal(face_b);
			bisector_offset = -(Eigen::Vector3d(normal_a[0], normal_a[1], normal_a[2]) +
				Eigen::Vector3d(normal_b[0], normal_b[1], normal_b[2])).normalized();

			// get the bisector contact normal
			Eigen::Vector3d bisector_contact_normal;// point from face_b to face_a
			Eigen::Vector3d outgoing_heh_vector(
				base_mesh_->point(base_mesh_->to_vertex_handle(outgoing_heh))[0] - base_mesh_->point(base_mesh_->from_vertex_handle(outgoing_heh))[0],
				base_mesh_->point(base_mesh_->to_vertex_handle(outgoing_heh))[1] - base_mesh_->point(base_mesh_->from_vertex_handle(outgoing_heh))[1],
				base_mesh_->point(base_mesh_->to_vertex_handle(outgoing_heh))[2] - base_mesh_->point(base_mesh_->from_vertex_handle(outgoing_heh))[2]);
			bisector_contact_normal = outgoing_heh_vector.cross(bisector_offset).normalized();

			// get the penrose contact normal
			const Eigen::Vector3d& penrose_normal = penrose_normal_[iContact];
			double dot_product = bisector_contact_normal.dot(penrose_normal);
			dot_normal[iEdge] = dot_product;
			if (dot_product >= 0.0)
			{
				is_positive_dot_normal[iEdge] = true;
			}
			else
			{
				is_positive_dot_normal[iEdge] = false;
			}

			// get the penrose tangent
			const Eigen::Vector3d& penrose_tangent = penrose_tangent_[iContact];
			double dot_product_tangent = bisector_contact_normal.dot(penrose_tangent);
			dot_tangent[iEdge] = dot_product_tangent;
			if (dot_product_tangent >= 0.0)
			{
				is_positive_dot_tangent[iEdge] = true;
			}
			else
			{
				is_positive_dot_tangent[iEdge] = false;
			}
		}

		// if (bisector contact normal oreinted correctly)  
		//		//face_b to face_a should be part_id1 to part_id2
		//		if (part_selected == part_id1)
		//			*face_a* is the one that should be changed from the part_selected to the other part(part_id2)
		//		else if (part_selected == part_id2)
		//			*face_b* is the one that should be changed from the part_selected to the other part(part_id1)
		// else (bisector contact normal oreinted incorrectly)
		//		//face_b to face_a should be part_id2 to part_id1
		//		if (part_selected == part_id1)
		//			*face_b* is the one that should be changed from the part_selected to the other part(part_id2)
		//      else if (part_selected == part_id2)
		//			*face_a* is the one that should be changed from the part_selected to the other part(part_id1)		

		// face_a is selected means that face_a is the one that should be changed from the part_selected to the other part
		vector<bool> is_face_a_selected(2);
		double dot_normal_divide_dot_tangent_1 = dot_normal[0] / dot_tangent[0];
		double dot_normal_divide_dot_tangent_2 = dot_normal[1] / dot_tangent[1];
		if (dot_normal_divide_dot_tangent_1 >= dot_normal_divide_dot_tangent_2)
		{
			// the bisector contact normal of edge 1 should be oriented such that its dot_tangent is positive
			if (is_positive_dot_tangent[0] == true)
			{
				// the bisector contact normal of edge 1 is already oriented correctly, i.e. face_b to face_a is part1 to part2
				if (part_selected[0] == part_id1)
				{
					is_face_a_selected[0] = true;
				}
				else
				{
					is_face_a_selected[0] = false;
				}
			}
			else
			{
				// the bisector contact normal of edge 1 is oriented incorrectly, i.e. face_b to face_a is part2 to part1
				if (part_selected[0] == part_id1)
				{
					is_face_a_selected[0] = false;
				}
				else
				{
					is_face_a_selected[0] = true;
				}
			}

			// the bisector contact normal of edge 2 should be oriented such that its dot_tangent is negative
			if (is_positive_dot_tangent[1] == false)
			{
				// the bisector contact normal of edge 2 is already oriented correctly, i.e. face_b to face_a is part1 to part2
				if (part_selected[1] == part_id1)
				{
					is_face_a_selected[1] = true;
				}
				else
				{
					is_face_a_selected[1] = false;
				}
			}
			else
			{
				// the bisector contact normal of edge 2 is oriented incorrectly, i.e. face_b to face_a is part2 to part1
				if (part_selected[1] == part_id1)
				{
					is_face_a_selected[1] = false;
				}
				else
				{
					is_face_a_selected[1] = true;
				}
			}
		}
		else
		{
			// the bisector contact normal of edge 1 should be oriented such that its dot_tangent is negative
			if (is_positive_dot_tangent[0] == false)
			{
				// the bisector contact normal of edge 1 is already oriented correctly, i.e. face_b to face_a is part1 to part2
				if (part_selected[0] == part_id1)
				{
					is_face_a_selected[0] = true;
				}
				else
				{
					is_face_a_selected[0] = false;
				}
			}
			else
			{
				// the bisector contact normal of edge 1 is oriented incorrectly, i.e. face_b to face_a is part2 to part1
				if (part_selected[0] == part_id1)
				{
					is_face_a_selected[0] = false;
				}
				else
				{
					is_face_a_selected[0] = true;
				}
			}

			// the bisector contact normal of edge 2 should be oriented such that its dot_tangent is positive
			if (is_positive_dot_tangent[1] == true)
			{
				// the bisector contact normal of edge 2 is already oriented correctly, i.e. face_b to face_a is part1 to part2
				if (part_selected[1] == part_id1)
				{
					is_face_a_selected[1] = true;
				}
				else
				{
					is_face_a_selected[1] = false;
				}
			}
			else
			{
				// the bisector contact normal of edge 2 is oriented incorrectly, i.e. face_b to face_a is part2 to part1
				if (part_selected[1] == part_id1)
				{
					is_face_a_selected[1] = false;
				}
				else
				{
					is_face_a_selected[1] = true;
				}
			}
		}

		if (dot_normal_divide_dot_tangent_1 >= dot_normal_divide_dot_tangent_2)
		{
			_constraint1_greater_index[iContact] = 0;
		}
		else
		{
			_constraint1_greater_index[iContact] = 1;
		}

		for (int iEdge = 0; iEdge < 2; ++iEdge)
		{
			// -------------------------------------------------------------------------------------------
			// redistribute faces (fill faces_part)
			// -------------------------------------------------------------------------------------------
			std::unordered_set<int> faces_part;// this is to store the faces that will be put from part_selected to the other part

			const OpenMesh::EdgeHandle& eh = _key_edges.back()[iEdge];
			const OpenMesh::VertexHandle& vtx = selected_vertices[iEdge];
			OpenMesh::HalfedgeHandle outgoing_heh = base_mesh_->halfedge_handle(eh, 0);// initialize outgoing halfedge
			if (base_mesh_->to_vertex_handle(outgoing_heh) == vtx) // this is not the outgoing one, reverse it
			{
				outgoing_heh = base_mesh_->opposite_halfedge_handle(outgoing_heh);
			}
			OpenMesh::FaceHandle face_a = base_mesh_->face_handle(outgoing_heh);
			OpenMesh::FaceHandle face_b = base_mesh_->opposite_face_handle(outgoing_heh);
			if (is_face_a_selected[iEdge])
			{
				// face_a is the one that should be changed from the part_selected to the other part
				// start from outgoing_heh,
				// iterate outgoing halfedges of vertex vtx counterclockwise, 
				// set the adjacent faces to faces_part, until we reach the contact edges

				OpenMesh::HalfedgeHandle heh = outgoing_heh;
				assert(base_mesh_->face_handle(heh) == face_a);
				while (std::find(contact_edges.begin(), contact_edges.end(), base_mesh_->edge_handle(heh)) == contact_edges.end())
				{
					OpenMesh::FaceHandle current_face = base_mesh_->face_handle(heh);
					if (current_face.is_valid()) // if the face is valid
					{
						faces_part.insert(current_face.idx()); // add the face to faces_part
					}
					else
					{
						break;
					}
					// move to the next halfedge in a smart way
					OpenMesh::HalfedgeHandle previous_heh = base_mesh_->prev_halfedge_handle(heh);
					OpenMesh::HalfedgeHandle counterclockwise_heh = base_mesh_->opposite_halfedge_handle(previous_heh);
					heh = counterclockwise_heh;
				}

			}
			else
			{
				// face_b to face_a should be part_id2 to part_id1
				// iterate incoming heh clockwise!

				OpenMesh::HalfedgeHandle incoming_heh = base_mesh_->opposite_halfedge_handle(outgoing_heh);
				assert(base_mesh_->face_handle(incoming_heh) == face_b);
				while (std::find(contact_edges.begin(), contact_edges.end(), base_mesh_->edge_handle(incoming_heh)) == contact_edges.end())
				{
					OpenMesh::FaceHandle current_face = base_mesh_->face_handle(incoming_heh);
					if (current_face.is_valid()) // if the face is valid
					{
						faces_part.insert(current_face.idx()); // add the face to faces_part
					}
					else
					{
						break;
					}
					// move to the next halfedge in a smart way
					OpenMesh::HalfedgeHandle next_heh = base_mesh_->next_halfedge_handle(incoming_heh);
					OpenMesh::HalfedgeHandle clockwise_heh = base_mesh_->opposite_halfedge_handle(next_heh);
					incoming_heh = clockwise_heh;
				}

			}

			// --------------------------------------------------------------------------------------
			// Relabel faces in face_clusters_redistributed
			// --------------------------------------------------------------------------------------

			int num_parts = face_clusters_redistributed.size();
			std::unordered_map<int, int> part_to_cluster_map;
			for (int iCluster = 0; iCluster < num_parts; ++iCluster)
			{
				const auto& cluster = face_clusters_redistributed[iCluster];
				if (cluster.face_ids_.size() != 1) {
					cout << "!!!!!!!!!!!!!!!!!!ERROR!!!!!!!!!!!!!: RedistributeFaces::Redistribute_1Ring: face_ids_ size is not 1!" << endl;
					continue;
				}
				int part_id = cluster.space_ids_[0];
				part_to_cluster_map[part_id] = iCluster; // map part id to cluster id
			}

			// Relabel faces 
			// remove all the faces_part in part_selected, add them to the other part
			int selected_cluster_id = part_to_cluster_map[part_selected[iEdge]];
			int other_part_id = (part_selected[iEdge] == smaller_part_id) ? larger_part_id : smaller_part_id; // the other part id
			int other_cluster_id = part_to_cluster_map[other_part_id]; // the other cluster id
			vector<int>& faces_selected = face_clusters_redistributed[selected_cluster_id].face_ids_[0];
			vector<int>& faces_other = face_clusters_redistributed[other_cluster_id].face_ids_[0];


			//cout << "On contact pair " << smaller_part_id << " - " << larger_part_id
			//	<< ", selected cluster id: " << selected_cluster_id
			//	<< ", other cluster id: " << other_cluster_id
			//	<< ", faces_selected size: " << faces_selected.size()
			//	<< ", faces_other size: " << faces_other.size() << endl;
			// add the faces_part to the other part
			for (const auto& f : faces_part)
			{
				if (std::find(faces_other.begin(), faces_other.end(), f) == faces_other.end()) // if the face is not already in faces1
				{
					faces_other.push_back(f); // add the face to faces_other
					//cout << "================add face " << f << " to other part " << other_part_id << endl;
				}
			}
			// remove all the faces_part in face_clusters_redistributed[cluster_id1].face_ids_[0]
			// std::remove_if reorders faces_selected so that all elements not found in faces_part stay at the beginning.
			// The lambda[&](int val) checks if val exists in faces_part by using unordered_set::count.
			//	erase() trims off the trailing, now - unused portion of the vector.
			for (const auto& f : faces_part) {
				cout << f << " ";
			}
			faces_selected.erase(
				std::remove_if(faces_selected.begin(), faces_selected.end(),
					[&](int val) { return faces_part.count(val) > 0; }),
				faces_selected.end());
			cout << endl;
		}
	}
}

void RedistributeFaces::RedistributeBySwap_1Ring_TwoSides(vector<FaceCluster::ClusterInfo>& _redistributed, vector<vector<OpenMesh::EdgeHandle>>& _key_edges,
	RenderElements* _render, bool _debug)
{
	const int k_ring = 1;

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

		// find contact edges and neighbor info for this pair
		SurfaceContactInfo find_contact_edges(*base_mesh_, face_clusters_redistributed);

		// !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
		// !!!BIG NOTE!!! in contact info, part1 is smaller_part_id and part2 is larger_part_id
		// !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

		SurfaceContactInfo::ContactInfo contact_info;
		find_contact_edges.FindPairContactInfo(k_ring, smaller_part_id, larger_part_id, contact_info);

		//cout << "number of contact edges: " << contact_info.contact_edges.size() << endl;

		// visulaize the contact edges
		if (_render != nullptr && 0)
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

		// edges that cannot be taken: the contact edges and the neighbor edges of two end vertices of the contact polyline
		// build some datastructure to store the edges that cannot be taken, when we choose edges for redistribution, detect if the edge is in this datastructure
		unordered_set<OpenMesh::EdgeHandle> forbidden_edges;
		// Add contact edges to forbidden edges  
		for (const auto& edge : contact_info.contact_edges)
		{
			forbidden_edges.insert(base_mesh_->edge_handle(edge));
		}
		vector<OpenMesh::VertexHandle> end_vertices{ base_mesh_->from_vertex_handle(contact_info.contact_edges[0]), base_mesh_->to_vertex_handle(contact_info.contact_edges.back()) };
		// from all the outgoing edges of the end vertices, add them to forbidden edges, it doesn't matter if the edge is in other unrelated parts
		for (const auto& vertex : end_vertices)
		{
			for (const auto& heh : base_mesh_->voh_range(vertex)) // vertex outgoing halfedges
			{
				forbidden_edges.insert(base_mesh_->edge_handle(heh));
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

		// select the vertices around the one-third and two-thirds of the contact edges
		int num_contact_edges = contact_info.contact_edges.size();
		vector<int> selecte_vertices_ids(2);// this index suits contact_vertices
		SelectVertices(num_contact_edges, selecte_vertices_ids);
		//assert(num_contact_edges >= 4); // at least 4 contact edges are needed to redistribute faces
		//vector<int> selecte_vertices_ids(2);// this index suits contact_vertices
		//if (num_contact_edges % 2 == 0) // even
		//{
		//	int temp0 = num_contact_edges / 2;
		//	int divide_2_ceiling = (temp0 + 1) / 2;// Integer division in C++ truncates toward zero. Adding 1 to a before dividing ensures that odd values round up.
		//
		//	selecte_vertices_ids[0] = divide_2_ceiling - 1;
		//	selecte_vertices_ids[1] = contact_vertices.size() - 1 - selecte_vertices_ids[0];// the symmetric one
		//}
		//else // odd
		//{
		//	int temp0 = (num_contact_edges - 1) / 2;
		//	int divide_2_ceiling = (temp0 + 1) / 2;
		//
		//	selecte_vertices_ids[0] = divide_2_ceiling;
		//	selecte_vertices_ids[1] = contact_vertices.size() - 1 - selecte_vertices_ids[0] + 1;// the symmetric one + 1 to separate them
		//}

		// for each vertex, find the optimal choice of two edges, 
		// give each vertex a measure (sum of each edge measure)
		Eigen::Vector3d relative_velocity;
		part_graph_->GetRelativeVelocity(smaller_part_id, larger_part_id, relative_velocity);
		vector<OpenMesh::EdgeHandle> best_edges(2);
		vector<int> part_selected(2); // part_selected[i] is for selected_vertex[i]
		for (int iVertex = 0; iVertex < 2; ++iVertex)
		{
			const auto& vertex = contact_vertices[selecte_vertices_ids[iVertex]];
			double max_measure_part1 = -1.0;
			double max_measure_part2 = -1.0;

			// find the best edge for the current vertex in part 1
			OpenMesh::EdgeHandle best_edges_part1;
			FindBestEdge(forbidden_edges, relative_velocity, neighbor_edges_part1[selecte_vertices_ids[iVertex]],
				best_edges_part1, max_measure_part1);
			// find the best edge for the current vertex in part 2
			OpenMesh::EdgeHandle best_edges_part2;
			FindBestEdge(forbidden_edges, relative_velocity, neighbor_edges_part2[selecte_vertices_ids[iVertex]],
				best_edges_part2, max_measure_part2);
			if (max_measure_part1 < 0.0)
			{
				//// Todo remesh, so that best_edges_part1 is valid
				//// implement first, then convert to a function
				//std::unordered_map<int, std::vector<OpenPolyMesh::HalfedgeHandle>> subdiv_map_handle;

				//// check split_edge and insert_edge doc here 
				////  I find that insert edge automatically creates the opposite halfedge,
				//// (i.e. it split the face in half, the old face id is the other half, the new face is the new half)
				//// if I insert the opposite halfedge, it will create a boundary seam at the split edge.
				//// https://www.graphics.rwth-aachen.de/media/openmesh_static/Documentations/OpenMesh-9.0-Documentation/a02618.html#ab0b6766663c8bf454322d203fc8c6698

				//// split the edge in the remeshed mesh
				//OpenPolyMesh::EdgeHandle eh = remeshed.edge_handle(edge);
				//if (!remeshed.is_valid_handle(eh)) continue;

				//// find the middle point of the edge
				//OpenPolyMesh::HalfedgeHandle heh0 = remeshed.halfedge_handle(eh, 0);
				//OpenPolyMesh::VertexHandle v0 = remeshed.from_vertex_handle(heh0);
				//OpenPolyMesh::VertexHandle v1 = remeshed.to_vertex_handle(heh0);
				//OpenPolyMesh::Point p0 = remeshed.point(v0);
				//OpenPolyMesh::Point p1 = remeshed.point(v1);
				//OpenPolyMesh::Point mid_point = (p0 + p1) / 2.0;
				//// add a new vertex at the middle point
				//OpenPolyMesh::VertexHandle new_vh = remeshed.add_vertex(mid_point);
				//vector<OpenPolyMesh::HalfedgeHandle> two_heh = { remeshed.halfedge_handle(eh, 0), remeshed.halfedge_handle(eh, 1) };
				//vector<OpenPolyMesh::FaceHandle> two_fh = { remeshed.face_handle(two_heh[0]), remeshed.face_handle(two_heh[1]) };

				//// split the edge
				//remeshed.split_edge(eh, new_vh);
				////cout << "newly created vertex id: " << new_vh.idx() << endl;// id is n_vertices()


				//// split the face to two that contains this edge, split at the new vertex
				//for (int iHalf = 0; iHalf < two_fh.size(); ++iHalf)
				//{
				//	// get the face handle of the halfedge
				//	int orig_face_id = two_fh[iHalf].idx();// remember the original face id

				//	// split the face to two by insert two halfedges
				//	// find the halfedge of this face that has the new vertex as from vertex
				//	OpenPolyMesh::HalfedgeHandle heh_to_new_vertex;// to vertex of the halfedge is the new vertex
				//	for (auto heh_iter = remeshed.fh_begin(two_fh[iHalf]); heh_iter.is_valid(); ++heh_iter)
				//	{
				//		if (remeshed.to_vertex_handle(*heh_iter) == new_vh)
				//		{
				//			heh_to_new_vertex = *heh_iter;
				//			break;
				//		}
				//	}
				//	OpenPolyMesh::HalfedgeHandle heh_from_new_vertex;// from vertex of the halfedge is the new vertex
				//	for (auto heh_iter = remeshed.fh_begin(two_fh[iHalf]); heh_iter.is_valid(); ++heh_iter)
				//	{
				//		if (remeshed.from_vertex_handle(*heh_iter) == new_vh)
				//		{
				//			heh_from_new_vertex = *heh_iter;
				//			break;
				//		}
				//	}

				//	// the halfedge that will be connected to split the face
				//	OpenPolyMesh::HalfedgeHandle connected_heh_prev = remeshed.next_halfedge_handle(heh_from_new_vertex);
				//	OpenPolyMesh::VertexHandle connected_vh = remeshed.to_vertex_handle(connected_heh_prev);
				//	OpenPolyMesh::HalfedgeHandle connected_heh_next = remeshed.next_halfedge_handle(connected_heh_prev);

				//	// the new halfedges that will be inserted to split the face
				//	OpenPolyMesh::HalfedgeHandle new_halfedge1 = remeshed.insert_edge(heh_to_new_vertex, connected_heh_next);

				//	//OpenPolyMesh::HalfedgeHandle new_halfedge2 = remeshed.insert_edge(connected_heh_prev, heh_from_new_vertex);
				//	//cout << "nubmer of faces after insert: " << remeshed.n_faces() << endl;

				//	// store the two new faces ids // new face id is n_faces()

				//	//vector<OpenMesh::FaceHandle> two_new_fh = { remeshed.face_handle(new_halfedge1), remeshed.face_handle(new_halfedge2) };
				//	subdiv_map_handle[orig_face_id].push_back(new_halfedge1);
				//	subdiv_map_handle[orig_face_id].push_back(remeshed.opposite_halfedge_handle(new_halfedge1));


				//}

				//// ----------------------------------------------------------------------------------
				//// map the face_clusters_distributed index to the remeshed mesh
				//// ----------------------------------------------------------------------------------

				//std::unordered_map<int, std::vector<int>> subdiv_map;
				//subdiv_map.reserve(subdiv_map_handle.size());
				//for (const auto& pair : subdiv_map_handle) {
				//	subdiv_map[pair.first] = std::vector<int>(pair.second.size());
				//	for (int i = 0; i < pair.second.size(); ++i) {
				//		subdiv_map[pair.first][i] = remeshed.face_handle(pair.second[i]).idx();
				//	}
				//}

				//const OpenPolyMesh& orig_mesh = open_poly_mesh;
				//const vector<FaceCluster::ClusterInfo>& orig_clusters = face_clusters_distributed;
				//// Inline helper: build a stable ¡°signature¡± for any face by
				//// sorting its vertex©\coordinates and serializing them.
				//auto make_sig = [&](const OpenPolyMesh& mesh,
				//	OpenPolyMesh::FaceHandle fh) -> std::string
				//	{
				//		std::vector<OpenPolyMesh::Point> P;
				//		P.reserve(3);
				//		for (auto fv = mesh.cfv_begin(fh); fv.is_valid(); ++fv)
				//			P.push_back(mesh.point(*fv));
				//		std::sort(P.begin(), P.end(), [](auto& A, auto& B) {
				//			if (A[0] != B[0]) return A[0] < B[0];
				//			if (A[1] != B[1]) return A[1] < B[1];
				//			return A[2] < B[2];
				//			});
				//		std::ostringstream oss;
				//		oss << std::fixed << std::setprecision(6);
				//		for (int i = 0; i < (int)P.size(); ++i) {
				//			if (i) oss << '|';
				//			oss << P[i][0] << ',' << P[i][1] << ',' << P[i][2];
				//		}
				//		return oss.str();
				//	};

				//// 1) Build signature ¡ú remeshed©\face©\idx multimap
				//std::unordered_multimap<std::string, int> sig2f;
				//sig2f.reserve(remeshed.n_faces());
				//for (auto fh : remeshed.faces())
				//	sig2f.emplace(make_sig(remeshed, fh), fh.idx());

				//// 2) Walk original clusters and rebuild their face lists
				//std::vector<FaceCluster::ClusterInfo> out;
				//out.reserve(orig_clusters.size());

				//for (const auto& iCluster : orig_clusters) {
				//	FaceCluster::ClusterInfo cluster2;
				//	cluster2.label_ = iCluster.label_;
				//	cluster2.space_ids_ = iCluster.space_ids_;

				//	for (const auto& iRegion : iCluster.face_ids_) {
				//		std::vector<int> new_region;
				//		new_region.reserve(iRegion.size());

				//		for (int orig_f : iRegion) {
				//			// if subdivided ¡ú splice in all its new faces
				//			auto sit = subdiv_map.find(orig_f);
				//			if (sit != subdiv_map.end()) {
				//				new_region.insert(
				//					new_region.end(),
				//					sit->second.begin(),
				//					sit->second.end()
				//				);
				//				continue;
				//			}

				//			// else rematch via signature
				//			auto fh0 = orig_mesh.face_handle(orig_f);
				//			auto sig = make_sig(orig_mesh, fh0);
				//			auto range = sig2f.equal_range(sig);
				//			if (range.first == range.second) {
				//				throw std::runtime_error(
				//					"remeshClusters: can't find face " +
				//					std::to_string(orig_f)
				//				);
				//			}
				//			// pick the first matching remeshed©\face
				//			new_region.push_back(range.first->second);
				//		}

				//		cluster2.face_ids_.push_back(std::move(new_region));
				//	}

				//	out.push_back(std::move(cluster2));
				//}

				//open_poly_mesh = remeshed;// update the open_poly_mesh with the remeshed mesh
				//face_clusters_distributed = out;
			}
			else if (max_measure_part2 < 0.0)
			{

			}
		}

		if (_render != nullptr && 0)
		{
			// add the edge to render
			Eigen::Vector3d color;// random color for every different pair of contact
			color << static_cast<double>(rand()) / RAND_MAX, static_cast<double>(rand()) / RAND_MAX, static_cast<double>(rand()) / RAND_MAX;
			for (int i = 0; i < selecte_vertices_ids.size(); ++i)
			{
				int index = selecte_vertices_ids[i];
				const auto& vertex = contact_vertices[index];
				const auto& best_edge = best_edges[i];
				// render the edges
				// convert edge to halfedge
				OpenMesh::HalfedgeHandle heh_part1 = base_mesh_->halfedge_handle(best_edge, 0);
				Eigen::Vector3d edge_point1_part1(base_mesh_->point(base_mesh_->from_vertex_handle(heh_part1))[0],
					base_mesh_->point(base_mesh_->from_vertex_handle(heh_part1))[1],
					base_mesh_->point(base_mesh_->from_vertex_handle(heh_part1))[2]);
				Eigen::Vector3d edge_point2_part1(base_mesh_->point(base_mesh_->to_vertex_handle(heh_part1))[0],
					base_mesh_->point(base_mesh_->to_vertex_handle(heh_part1))[1],
					base_mesh_->point(base_mesh_->to_vertex_handle(heh_part1))[2]);
				_render->AddEdge(edge_point1_part1, edge_point2_part1, color); // part 1 edge
			}
		}

	}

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

		cout << "number of contact edges: " << contact_info.contact_edges.size() << endl;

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
		// select the one-third and two-thirds vertices on the contact edges, should be simple and effective
		// allow to select the two edges on each side of the contact edge
		// ------------------------------------------------------------------------------------------
		// edges that cannot be taken: the contact edges and the neighbor edges of two end vertices of the contact polyline
		// build some datastructure to store the edges that cannot be taken, when we choose edges for redistribution, detect if the edge is in this datastructure
		unordered_set<OpenMesh::EdgeHandle> forbidden_edges;
		// Add contact edges to forbidden edges  
		for (const auto& edge : contact_info.contact_edges)
		{
			forbidden_edges.insert(base_mesh_->edge_handle(edge));
		}
		vector<OpenMesh::VertexHandle> end_vertices{ base_mesh_->from_vertex_handle(contact_info.contact_edges[0]), base_mesh_->to_vertex_handle(contact_info.contact_edges.back()) };
		// from all the outgoing edges of the end vertices, add them to forbidden edges, it doesn't matter if the edge is in other unrelated parts
		for (const auto& vertex : end_vertices)
		{
			for (const auto& heh : base_mesh_->voh_range(vertex)) // vertex outgoing halfedges
			{
				forbidden_edges.insert(base_mesh_->edge_handle(heh));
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

		// select the vertices around the one-third and two-thirds of the contact edges
		int num_contact_edges = contact_info.contact_edges.size();
		vector<int> selecte_vertices_ids(2);// this index suits contact_vertices
		SelectVertices(num_contact_edges, selecte_vertices_ids);
		//int num_contact_edges = contact_info.contact_edges.size();
		//assert(num_contact_edges >= 4); // at least 4 contact edges are needed to redistribute faces
		//vector<int> selecte_vertices_ids(2);// this index suits contact_vertices
		//if (num_contact_edges % 2 == 0) // even
		//{
		//	int temp0 = num_contact_edges / 2;
		//	int divide_2_ceiling = (temp0 + 1) / 2;// Integer division in C++ truncates toward zero. Adding 1 to a before dividing ensures that odd values round up.
		//
		//	selecte_vertices_ids[0] = divide_2_ceiling - 1;
		//	selecte_vertices_ids[1] = contact_vertices.size() - 1 - selecte_vertices_ids[0];// the symmetric one
		//}
		//else // odd
		//{
		//	int temp0 = (num_contact_edges - 1) / 2;
		//	int divide_2_ceiling = (temp0 + 1) / 2;
		//
		//	selecte_vertices_ids[0] = divide_2_ceiling;
		//	selecte_vertices_ids[1] = contact_vertices.size() - 1 - selecte_vertices_ids[0] + 1;// the symmetric one + 1 to separate them
		//}

		// for each vertex, find the optimal choice of two edges, 
		// give each vertex a measure (sum of each edge measure)
		Eigen::Vector3d relative_velocity;
		part_graph_->GetRelativeVelocity(smaller_part_id, larger_part_id, relative_velocity);
		vector<OpenMesh::EdgeHandle> best_edges(2);
		vector<OpenMesh::EdgeHandle> best_edges_other_part(2); // best edges on the other part
		vector<int> part_selected(2); // part_selected[i] is for selected_vertex[i]
		vector<int> part_selected_other_part(2); // part_selected[i] is for selected_vertex[i]
		for (int iVertex = 0; iVertex < 2; ++iVertex)
		{
			const auto& vertex = contact_vertices[selecte_vertices_ids[iVertex]];
			double max_measure_part1 = -1.0;
			double max_measure_part2 = -1.0;

			// find the best edge for the current vertex in part 1
			OpenMesh::EdgeHandle best_edges_part1;
			FindBestEdge(forbidden_edges, relative_velocity, neighbor_edges_part1[selecte_vertices_ids[iVertex]],
				best_edges_part1, max_measure_part1);
			// find the best edge for the current vertex in part 2
			OpenMesh::EdgeHandle best_edges_part2;
			FindBestEdge(forbidden_edges, relative_velocity, neighbor_edges_part2[selecte_vertices_ids[iVertex]],
				best_edges_part2, max_measure_part2);
			if (max_measure_part1 < 0.0 && max_measure_part2 < 0.0)
			{
				cout << "WARNING: RedistributeFaces::RedistributeBySwap_1Ring: no valid neighbor edge found for vertex " << vertex.idx() << endl;
				//continue; // skip this vertex if no valid edges found
			}
			if (max_measure_part1 >= max_measure_part2) // part 1 is selected
			{
				best_edges[iVertex] = best_edges_part1;
				part_selected[iVertex] = smaller_part_id; // part 1 is selected

				best_edges_other_part[iVertex] = best_edges_part2;
				part_selected_other_part[iVertex] = larger_part_id; // part 2 is selected
			}
			else // part 2 is selected
			{
				best_edges[iVertex] = best_edges_part2;
				part_selected[iVertex] = larger_part_id; // part 2 is selected

				best_edges_other_part[iVertex] = best_edges_part1;
				part_selected_other_part[iVertex] = smaller_part_id; // part 1 is selected
			}
		}

		if (_render != nullptr && 0)
		{
			// add the edge to render
			Eigen::Vector3d color;// random color for every different pair of contact
			color << static_cast<double>(rand()) / RAND_MAX, static_cast<double>(rand()) / RAND_MAX, static_cast<double>(rand()) / RAND_MAX;
			for (int i = 0; i < selecte_vertices_ids.size(); ++i)
			{
				int index = selecte_vertices_ids[i];
				const auto& vertex = contact_vertices[index];
				const auto& best_edge = best_edges[i];
				// render the edges
				// convert edge to halfedge
				OpenMesh::HalfedgeHandle heh_part1 = base_mesh_->halfedge_handle(best_edge, 0);
				Eigen::Vector3d edge_point1_part1(base_mesh_->point(base_mesh_->from_vertex_handle(heh_part1))[0],
					base_mesh_->point(base_mesh_->from_vertex_handle(heh_part1))[1],
					base_mesh_->point(base_mesh_->from_vertex_handle(heh_part1))[2]);
				Eigen::Vector3d edge_point2_part1(base_mesh_->point(base_mesh_->to_vertex_handle(heh_part1))[0],
					base_mesh_->point(base_mesh_->to_vertex_handle(heh_part1))[1],
					base_mesh_->point(base_mesh_->to_vertex_handle(heh_part1))[2]);
				_render->AddEdge(edge_point1_part1, edge_point2_part1, color); // part 1 edge
			}
		}


		// ---------------------------------------------------------------------------------------------
		// redistribute faces for the top two vertices
		// ---------------------------------------------------------------------------------------------
		// Get the two selected vertices and their best edges
		OpenMesh::VertexHandle vtx1 = contact_vertices[selecte_vertices_ids[0]];
		OpenMesh::VertexHandle vtx2 = contact_vertices[selecte_vertices_ids[1]];
		std::vector<OpenMesh::HalfedgeHandle> contact_subpath = ExtractContactSubPath(
			contact_info.contact_edges, vtx1, vtx2, *base_mesh_);

		// Convert to edge handles for polyline_edges set
		// add the selected edges
		_key_edges.push_back({ best_edges[0], best_edges[1] });

		// prepare infos
		vector<OpenMesh::VertexHandle> selected_vertices{ vtx1, vtx2 };
		unordered_set<OpenMesh::EdgeHandle> contact_edges;
		for (const auto& edge : contact_info.contact_edges)
		{
			contact_edges.insert(base_mesh_->edge_handle(edge));
		}
		bool is_same_face_selected = false;// check if the edges are selected on the same part and the same face side 
		if (part_selected[0] == part_selected[1])
		{
			vector<bool> is_face_a_selected(2);

			for (int iEdge = 0; iEdge < 2; ++iEdge)
			{
				// -------------------------------------------------------------------------------------------
				// for a key edge, decide which side should be which part
				// we check bisector contact normal dot penrose normal, 
				// the positive dot product result indicates the correct direction of the bisector contact normal,
				// and thus indicate which side should be which part
				// -------------------------------------------------------------------------------------------

				const OpenMesh::EdgeHandle& eh = _key_edges.back()[iEdge];
				const OpenMesh::VertexHandle& vtx = selected_vertices[iEdge];
				OpenMesh::HalfedgeHandle outgoing_heh = base_mesh_->halfedge_handle(eh, 0);// initialize outgoing halfedge
				if (base_mesh_->to_vertex_handle(outgoing_heh) == vtx) // this is not the outgoing one, reverse it
				{
					outgoing_heh = base_mesh_->opposite_halfedge_handle(outgoing_heh);
				}

				// get the bisector offset vector (negative of average of two faces normals)
				Eigen::Vector3d bisector_offset;
				OpenMesh::FaceHandle face_a = base_mesh_->face_handle(outgoing_heh);
				OpenMesh::FaceHandle face_b = base_mesh_->opposite_face_handle(outgoing_heh);
				if (!face_a.is_valid() || !face_b.is_valid()) {
					cout << "WARNING: RedistributeFaces::RedistributeBySwap_1Ring: Invalid face handle for edge " << eh.idx() << endl;
					continue; // skip this edge if the face handle is invalid
				}
				const auto& normal_a = base_mesh_->normal(face_a);
				const auto& normal_b = base_mesh_->normal(face_b);
				bisector_offset = -(Eigen::Vector3d(normal_a[0], normal_a[1], normal_a[2]) +
					Eigen::Vector3d(normal_b[0], normal_b[1], normal_b[2])).normalized();

				// get the bisector contact normal
				Eigen::Vector3d bisector_contact_normal;// point from face_b to face_a
				Eigen::Vector3d outgoing_heh_vector(
					base_mesh_->point(base_mesh_->to_vertex_handle(outgoing_heh))[0] - base_mesh_->point(base_mesh_->from_vertex_handle(outgoing_heh))[0],
					base_mesh_->point(base_mesh_->to_vertex_handle(outgoing_heh))[1] - base_mesh_->point(base_mesh_->from_vertex_handle(outgoing_heh))[1],
					base_mesh_->point(base_mesh_->to_vertex_handle(outgoing_heh))[2] - base_mesh_->point(base_mesh_->from_vertex_handle(outgoing_heh))[2]);
				bisector_contact_normal = outgoing_heh_vector.cross(bisector_offset).normalized();

				// get the penrose contact normal
				const Eigen::Vector3d& penrose_normal = penrose_normal_[iContact];

				double dot_product = bisector_contact_normal.dot(penrose_normal);
				// if (dot_product > 0.0)  
				//		//face_b to face_a should be part_id1 to part_id2
				//		if (part_selected == part_id1)
				//			*face_a* is the one that should be changed from the part_selected to the other part(part_id2)
				//		else if (part_selected == part_id2)
				//			*face_b* is the one that should be changed from the part_selected to the other part(part_id1)
				// else (dot_product < 0.0)
				//		//face_b to face_a should be part_id2 to part_id1
				//		if (part_selected == part_id1)
				//			*face_b* is the one that should be changed from the part_selected to the other part(part_id2)
				//      else if (part_selected == part_id2)
				//			*face_a* is the one that should be changed from the part_selected to the other part(part_id1)		
				// Notice that we can combine the four cases into two cases

				if (((dot_product > 0.0) && (part_selected[iEdge] == part_id1))
					|| ((dot_product <= 0.0) && (part_selected[iEdge] == part_id2)))
				{
					// face_a is the one that should be changed from the part_selected to the other part
					is_face_a_selected[iEdge] = true;

				}
				else
				{
					// face_b to face_a should be part_id2 to part_id1
					is_face_a_selected[iEdge] = false;
				}
			}

			if (is_face_a_selected[0] == is_face_a_selected[1]) // both edges are selected on the same face side
			{
				is_same_face_selected = true;
			}
		}

		if (is_same_face_selected == true)
		{
			// have to let part_selected[0] and part_selected[1] NOT be the same
			best_edges[0] = best_edges_other_part[0];
			part_selected[0] = part_selected_other_part[0]; // swap the part selected
			_key_edges.back()[0] = best_edges[0]; // update the key edges

			if (best_edges_other_part[0].is_valid() == false)
			{
				cout << "ERROR!!!!!!!!!!!!!!!!!! RedistributeFaces::RedistributeBySwap_1Ring: We want to switch side, but best_edges_other_part[0] is not valid!" << endl;
			}
		}


		for (int iEdge = 0; iEdge < 2; ++iEdge)
		{
			// -------------------------------------------------------------------------------------------
			// for a key edge, decide which side should be which part
			// we check bisector contact normal dot penrose normal, 
			// the positive dot product result indicates the correct direction of the bisector contact normal,
			// and thus indicate which side should be which part
			// -------------------------------------------------------------------------------------------

			const OpenMesh::EdgeHandle& eh = _key_edges.back()[iEdge];
			const OpenMesh::VertexHandle& vtx = selected_vertices[iEdge];
			OpenMesh::HalfedgeHandle outgoing_heh = base_mesh_->halfedge_handle(eh, 0);// initialize outgoing halfedge
			if (base_mesh_->to_vertex_handle(outgoing_heh) == vtx) // this is not the outgoing one, reverse it
			{
				outgoing_heh = base_mesh_->opposite_halfedge_handle(outgoing_heh);
			}

			// get the bisector offset vector (negative of average of two faces normals)
			Eigen::Vector3d bisector_offset;
			OpenMesh::FaceHandle face_a = base_mesh_->face_handle(outgoing_heh);
			OpenMesh::FaceHandle face_b = base_mesh_->opposite_face_handle(outgoing_heh);
			if (!face_a.is_valid() || !face_b.is_valid()) {
				cout << "WARNING: RedistributeFaces::RedistributeBySwap_1Ring: Invalid face handle for edge " << eh.idx() << endl;
				continue; // skip this edge if the face handle is invalid
			}
			const auto& normal_a = base_mesh_->normal(face_a);
			const auto& normal_b = base_mesh_->normal(face_b);
			bisector_offset = -(Eigen::Vector3d(normal_a[0], normal_a[1], normal_a[2]) +
				Eigen::Vector3d(normal_b[0], normal_b[1], normal_b[2])).normalized();

			// get the bisector contact normal
			Eigen::Vector3d bisector_contact_normal;// point from face_b to face_a
			Eigen::Vector3d outgoing_heh_vector(
				base_mesh_->point(base_mesh_->to_vertex_handle(outgoing_heh))[0] - base_mesh_->point(base_mesh_->from_vertex_handle(outgoing_heh))[0],
				base_mesh_->point(base_mesh_->to_vertex_handle(outgoing_heh))[1] - base_mesh_->point(base_mesh_->from_vertex_handle(outgoing_heh))[1],
				base_mesh_->point(base_mesh_->to_vertex_handle(outgoing_heh))[2] - base_mesh_->point(base_mesh_->from_vertex_handle(outgoing_heh))[2]);
			bisector_contact_normal = outgoing_heh_vector.cross(bisector_offset).normalized();

			// get the penrose contact normal
			const Eigen::Vector3d& penrose_normal = penrose_normal_[iContact];

			double dot_product = bisector_contact_normal.dot(penrose_normal);
			// if (dot_product > 0.0)  
			//		//face_b to face_a should be part_id1 to part_id2
			//		if (part_selected == part_id1)
			//			*face_a* is the one that should be changed from the part_selected to the other part(part_id2)
			//		else if (part_selected == part_id2)
			//			*face_b* is the one that should be changed from the part_selected to the other part(part_id1)
			// else (dot_product < 0.0)
			//		//face_b to face_a should be part_id2 to part_id1
			//		if (part_selected == part_id1)
			//			*face_b* is the one that should be changed from the part_selected to the other part(part_id2)
			//      else if (part_selected == part_id2)
			//			*face_a* is the one that should be changed from the part_selected to the other part(part_id1)		
			// Notice that we can combine the four cases into two cases
			// -------------------------------------------------------------------------------------------
			// redistribute faces (fill faces_part)
			// -------------------------------------------------------------------------------------------
			std::unordered_set<int> faces_part;// this is to store the faces that will be put from part_selected to the other part

			if (((dot_product > 0.0) && (part_selected[iEdge] == part_id1))
				|| ((dot_product <= 0.0) && (part_selected[iEdge] == part_id2)))
			{
				// face_a is the one that should be changed from the part_selected to the other part
				// start from outgoing_heh,
				// iterate outgoing halfedges of vertex vtx counterclockwise, 
				// set the adjacent faces to faces_part, until we reach the contact edges

				OpenMesh::HalfedgeHandle heh = outgoing_heh;
				assert(base_mesh_->face_handle(heh) == face_a);
				while (std::find(contact_edges.begin(), contact_edges.end(), base_mesh_->edge_handle(heh)) == contact_edges.end())
				{
					OpenMesh::FaceHandle current_face = base_mesh_->face_handle(heh);
					if (current_face.is_valid()) // if the face is valid
					{
						faces_part.insert(current_face.idx()); // add the face to faces_part
					}
					// move to the next halfedge in a smart way
					OpenMesh::HalfedgeHandle previous_heh = base_mesh_->prev_halfedge_handle(heh);
					OpenMesh::HalfedgeHandle counterclockwise_heh = base_mesh_->opposite_halfedge_handle(previous_heh);
					heh = counterclockwise_heh;
				}

			}
			else
			{
				// face_b to face_a should be part_id2 to part_id1
				// iterate incoming heh clockwise!

				OpenMesh::HalfedgeHandle incoming_heh = base_mesh_->opposite_halfedge_handle(outgoing_heh);
				assert(base_mesh_->face_handle(incoming_heh) == face_b);
				while (std::find(contact_edges.begin(), contact_edges.end(), base_mesh_->edge_handle(incoming_heh)) == contact_edges.end())
				{
					OpenMesh::FaceHandle current_face = base_mesh_->face_handle(incoming_heh);
					if (current_face.is_valid()) // if the face is valid
					{
						faces_part.insert(current_face.idx()); // add the face to faces_part
					}
					// move to the next halfedge in a smart way
					OpenMesh::HalfedgeHandle next_heh = base_mesh_->next_halfedge_handle(incoming_heh);
					OpenMesh::HalfedgeHandle clockwise_heh = base_mesh_->opposite_halfedge_handle(next_heh);
					incoming_heh = clockwise_heh;
				}

			}

			// --------------------------------------------------------------------------------------
			// Relabel faces in face_clusters_redistributed
			// --------------------------------------------------------------------------------------

			int num_parts = face_clusters_redistributed.size();
			std::unordered_map<int, int> part_to_cluster_map;
			for (int iCluster = 0; iCluster < num_parts; ++iCluster)
			{
				const auto& cluster = face_clusters_redistributed[iCluster];
				if (cluster.face_ids_.size() != 1) {
					cout << "!!!!!!!!!!!!!!!!!!ERROR!!!!!!!!!!!!!: RedistributeFaces::Redistribute_1Ring: face_ids_ size is not 1!" << endl;
					continue;
				}
				int part_id = cluster.space_ids_[0];
				part_to_cluster_map[part_id] = iCluster; // map part id to cluster id
			}

			// Relabel faces 
			// remove all the faces_part in part_selected, add them to the other part
			int selected_cluster_id = part_to_cluster_map[part_selected[iEdge]];
			int other_part_id = (part_selected[iEdge] == smaller_part_id) ? larger_part_id : smaller_part_id; // the other part id
			int other_cluster_id = part_to_cluster_map[other_part_id]; // the other cluster id
			vector<int>& faces_selected = face_clusters_redistributed[selected_cluster_id].face_ids_[0];
			vector<int>& faces_other = face_clusters_redistributed[other_cluster_id].face_ids_[0];


			//cout << "On contact pair " << smaller_part_id << " - " << larger_part_id
			//	<< ", selected cluster id: " << selected_cluster_id
			//	<< ", other cluster id: " << other_cluster_id
			//	<< ", faces_selected size: " << faces_selected.size()
			//	<< ", faces_other size: " << faces_other.size() << endl;
			// add the faces_part to the other part
			for (const auto& f : faces_part)
			{
				if (std::find(faces_other.begin(), faces_other.end(), f) == faces_other.end()) // if the face is not already in faces1
				{
					faces_other.push_back(f); // add the face to faces_other
					//cout << "================add face " << f << " to other part " << other_part_id << endl;
				}
			}
			// remove all the faces_part in face_clusters_redistributed[cluster_id1].face_ids_[0]
			// std::remove_if reorders faces_selected so that all elements not found in faces_part stay at the beginning.
			// The lambda[&](int val) checks if val exists in faces_part by using unordered_set::count.
			//	erase() trims off the trailing, now - unused portion of the vector.
			for (const auto& f : faces_part) {
				cout << f << " ";
			}
			faces_selected.erase(
				std::remove_if(faces_selected.begin(), faces_selected.end(),
					[&](int val) { return faces_part.count(val) > 0; }),
				faces_selected.end());
			cout << endl;
		}
	}
}


void RedistributeFaces::RedistributeBySwap_1Ring(vector<FaceCluster::ClusterInfo>& _redistributed, vector<vector<OpenMesh::EdgeHandle>>& _key_edges,
	RenderElements* _render, bool _debug)
{
	const int k_ring = 1;

	// redistribute key contact pair 1 ring faces one by one
	_redistributed = *original_face_cluster_;
	vector<FaceCluster::ClusterInfo>& face_clusters_redistributed = _redistributed;
	_key_edges.clear();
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

		cout << "number of contact edges: " << contact_info.contact_edges.size() << endl;

		// visulaize the contact edges
		if (_render != nullptr && 0)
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
		// select the one-third and two-thirds vertices on the contact edges, should be simple and effective
		// allow to select the two edges on each side of the contact edge
		// ------------------------------------------------------------------------------------------
		// edges that cannot be taken: the contact edges and the neighbor edges of two end vertices of the contact polyline
		// build some datastructure to store the edges that cannot be taken, when we choose edges for redistribution, detect if the edge is in this datastructure
		unordered_set<OpenMesh::EdgeHandle> forbidden_edges;
		// Add contact edges to forbidden edges  
		for (const auto& edge : contact_info.contact_edges)
		{
			forbidden_edges.insert(base_mesh_->edge_handle(edge));
		}
		vector<OpenMesh::VertexHandle> end_vertices{ base_mesh_->from_vertex_handle(contact_info.contact_edges[0]), base_mesh_->to_vertex_handle(contact_info.contact_edges.back()) };
		// from all the outgoing edges of the end vertices, add them to forbidden edges, it doesn't matter if the edge is in other unrelated parts
		for (const auto& vertex : end_vertices)
		{
			for (const auto& heh : base_mesh_->voh_range(vertex)) // vertex outgoing halfedges
			{
				forbidden_edges.insert(base_mesh_->edge_handle(heh));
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

		// select the vertices around the one-third and two-thirds of the contact edges
		int num_contact_edges = contact_info.contact_edges.size();
		assert(num_contact_edges >= 4); // at least 4 contact edges are needed to redistribute faces
		vector<int> selecte_vertices_ids(2);// this index suits contact_vertices
		if (num_contact_edges % 2 == 0) // even
		{
			int temp0 = num_contact_edges / 2;
			int divide_2_ceiling = (temp0 + 1) / 2;// Integer division in C++ truncates toward zero. Adding 1 to a before dividing ensures that odd values round up.

			selecte_vertices_ids[0] = divide_2_ceiling - 1;
			selecte_vertices_ids[1] = contact_vertices.size() - 1 - selecte_vertices_ids[0];// the symmetric one
		}
		else // odd
		{
			int temp0 = (num_contact_edges - 1) / 2;
			int divide_2_ceiling = (temp0 + 1) / 2;

			selecte_vertices_ids[0] = divide_2_ceiling;
			selecte_vertices_ids[1] = contact_vertices.size() - 1 - selecte_vertices_ids[0] + 1;// the symmetric one + 1 to separate them
		}

		// for each vertex, find the optimal choice of two edges, 
		// give each vertex a measure (sum of each edge measure)
		Eigen::Vector3d relative_velocity;
		part_graph_->GetRelativeVelocity(smaller_part_id, larger_part_id, relative_velocity);
		vector<OpenMesh::EdgeHandle> best_edges(2);
		vector<int> part_selected(2); // part_selected[i] is for selected_vertex[i]
		for (int iVertex = 0; iVertex < 2; ++iVertex)
		{
			const auto& vertex = contact_vertices[selecte_vertices_ids[iVertex]];
			double max_measure_part1 = -1.0;
			double max_measure_part2 = -1.0;

			// find the best edge for the current vertex in part 1
			OpenMesh::EdgeHandle best_edges_part1;
			FindBestEdge(forbidden_edges, relative_velocity, neighbor_edges_part1[selecte_vertices_ids[iVertex]],
				best_edges_part1, max_measure_part1);
			// find the best edge for the current vertex in part 2
			OpenMesh::EdgeHandle best_edges_part2;
			FindBestEdge(forbidden_edges, relative_velocity, neighbor_edges_part2[selecte_vertices_ids[iVertex]],
				best_edges_part2, max_measure_part2);
			if (max_measure_part1 < 0.0 && max_measure_part2 < 0.0)
			{
				cout << "WARNING: RedistributeFaces::RedistributeBySwap_1Ring: no valid neighbor edge found for vertex " << vertex.idx() << endl;
				//continue; // skip this vertex if no valid edges found
			}
			if (max_measure_part1 >= max_measure_part2) // part 1 is selected
			{
				best_edges[iVertex] = best_edges_part1;
				part_selected[iVertex] = smaller_part_id; // part 1 is selected
			}
			else // part 2 is selected
			{
				best_edges[iVertex] = best_edges_part2;
				part_selected[iVertex] = larger_part_id; // part 2 is selected
			}
		}

		if (_render != nullptr && 0)
		{
			// add the edge to render
			Eigen::Vector3d color;// random color for every different pair of contact
			color << static_cast<double>(rand()) / RAND_MAX, static_cast<double>(rand()) / RAND_MAX, static_cast<double>(rand()) / RAND_MAX;
			for (int i = 0; i < selecte_vertices_ids.size(); ++i)
			{
				int index = selecte_vertices_ids[i];
				const auto& vertex = contact_vertices[index];
				const auto& best_edge = best_edges[i];
				// render the edges
				// convert edge to halfedge
				OpenMesh::HalfedgeHandle heh_part1 = base_mesh_->halfedge_handle(best_edge, 0);
				Eigen::Vector3d edge_point1_part1(base_mesh_->point(base_mesh_->from_vertex_handle(heh_part1))[0],
					base_mesh_->point(base_mesh_->from_vertex_handle(heh_part1))[1],
					base_mesh_->point(base_mesh_->from_vertex_handle(heh_part1))[2]);
				Eigen::Vector3d edge_point2_part1(base_mesh_->point(base_mesh_->to_vertex_handle(heh_part1))[0],
					base_mesh_->point(base_mesh_->to_vertex_handle(heh_part1))[1],
					base_mesh_->point(base_mesh_->to_vertex_handle(heh_part1))[2]);
				_render->AddEdge(edge_point1_part1, edge_point2_part1, color); // part 1 edge
			}
		}


		// ---------------------------------------------------------------------------------------------
		// redistribute faces for the top two vertices
		// ---------------------------------------------------------------------------------------------
		// Get the two selected vertices and their best edges
		OpenMesh::VertexHandle vtx1 = contact_vertices[selecte_vertices_ids[0]];
		OpenMesh::VertexHandle vtx2 = contact_vertices[selecte_vertices_ids[1]];
		std::vector<OpenMesh::HalfedgeHandle> contact_subpath = ExtractContactSubPath(
			contact_info.contact_edges, vtx1, vtx2, *base_mesh_);

		// Convert to edge handles for polyline_edges set
		// add the selected edges
		OpenMesh::EdgeHandle edge1 = best_edges[0];
		OpenMesh::EdgeHandle edge2 = best_edges[1];
		_key_edges.push_back({ edge1, edge2 });

		// prepare infos
		vector<OpenMesh::VertexHandle> selected_vertices{ vtx1, vtx2 };
		unordered_set<OpenMesh::EdgeHandle> contact_edges;
		for (const auto& edge : contact_info.contact_edges)
		{
			contact_edges.insert(base_mesh_->edge_handle(edge));
		}
		for (int iEdge = 0; iEdge < 2; ++iEdge)
		{
			// -------------------------------------------------------------------------------------------
			// for a key edge, decide which side should be which part
			// we check bisector contact normal dot penrose normal, 
			// the positive dot product result indicates the correct direction of the bisector contact normal,
			// and thus indicate which side should be which part
			// -------------------------------------------------------------------------------------------

			const OpenMesh::EdgeHandle& eh = _key_edges.back()[iEdge];
			const OpenMesh::VertexHandle& vtx = selected_vertices[iEdge];
			OpenMesh::HalfedgeHandle outgoing_heh = base_mesh_->halfedge_handle(eh, 0);// initialize outgoing halfedge
			if (base_mesh_->to_vertex_handle(outgoing_heh) == vtx) // this is not the outgoing one, reverse it
			{
				outgoing_heh = base_mesh_->opposite_halfedge_handle(outgoing_heh);
			}

			// get the bisector offset vector (negative of average of two faces normals)
			Eigen::Vector3d bisector_offset;
			OpenMesh::FaceHandle face_a = base_mesh_->face_handle(outgoing_heh);
			OpenMesh::FaceHandle face_b = base_mesh_->opposite_face_handle(outgoing_heh);
			if (!face_a.is_valid() || !face_b.is_valid()) {
				cout << "WARNING: RedistributeFaces::RedistributeBySwap_1Ring: Invalid face handle for edge " << eh.idx() << endl;
				continue; // skip this edge if the face handle is invalid
			}
			const auto& normal_a = base_mesh_->normal(face_a);
			const auto& normal_b = base_mesh_->normal(face_b);
			bisector_offset = -(Eigen::Vector3d(normal_a[0], normal_a[1], normal_a[2]) +
				Eigen::Vector3d(normal_b[0], normal_b[1], normal_b[2])).normalized();

			// get the bisector contact normal
			Eigen::Vector3d bisector_contact_normal;// point from face_b to face_a
			Eigen::Vector3d outgoing_heh_vector(
				base_mesh_->point(base_mesh_->to_vertex_handle(outgoing_heh))[0] - base_mesh_->point(base_mesh_->from_vertex_handle(outgoing_heh))[0],
				base_mesh_->point(base_mesh_->to_vertex_handle(outgoing_heh))[1] - base_mesh_->point(base_mesh_->from_vertex_handle(outgoing_heh))[1],
				base_mesh_->point(base_mesh_->to_vertex_handle(outgoing_heh))[2] - base_mesh_->point(base_mesh_->from_vertex_handle(outgoing_heh))[2]);
			bisector_contact_normal = outgoing_heh_vector.cross(bisector_offset).normalized();

			// get the penrose contact normal
			const Eigen::Vector3d& penrose_normal = penrose_normal_[iContact];

			double dot_product = bisector_contact_normal.dot(penrose_normal);
			// if (dot_product > 0.0)  
			//		//face_b to face_a should be part_id1 to part_id2
			//		if (part_selected == part_id1)
			//			*face_a* is the one that should be changed from the part_selected to the other part(part_id2)
			//		else if (part_selected == part_id2)
			//			*face_b* is the one that should be changed from the part_selected to the other part(part_id1)
			// else (dot_product < 0.0)
			//		//face_b to face_a should be part_id2 to part_id1
			//		if (part_selected == part_id1)
			//			*face_b* is the one that should be changed from the part_selected to the other part(part_id2)
			//      else if (part_selected == part_id2)
			//			*face_a* is the one that should be changed from the part_selected to the other part(part_id1)		
			// Notice that we can combine the four cases into two cases
			// -------------------------------------------------------------------------------------------
			// redistribute faces (fill faces_part)
			// -------------------------------------------------------------------------------------------
			std::unordered_set<int> faces_part;// this is to store the faces that will be put from part_selected to the other part

			if (((dot_product > 0.0) && (part_selected[iEdge] == part_id1))
				|| ((dot_product <= 0.0) && (part_selected[iEdge] == part_id2)))
			{
				// face_a is the one that should be changed from the part_selected to the other part
				// start from outgoing_heh,
				// iterate outgoing halfedges of vertex vtx counterclockwise, 
				// set the adjacent faces to faces_part, until we reach the contact edges

				OpenMesh::HalfedgeHandle heh = outgoing_heh;
				assert(base_mesh_->face_handle(heh) == face_a);
				while (std::find(contact_edges.begin(), contact_edges.end(), base_mesh_->edge_handle(heh)) == contact_edges.end())
				{
					OpenMesh::FaceHandle current_face = base_mesh_->face_handle(heh);
					if (current_face.is_valid()) // if the face is valid
					{
						faces_part.insert(current_face.idx()); // add the face to faces_part
					}
					// move to the next halfedge in a smart way
					OpenMesh::HalfedgeHandle previous_heh = base_mesh_->prev_halfedge_handle(heh);
					OpenMesh::HalfedgeHandle counterclockwise_heh = base_mesh_->opposite_halfedge_handle(previous_heh);
					heh = counterclockwise_heh;
				}

			}
			else
			{
				// face_b to face_a should be part_id2 to part_id1
				// iterate incoming heh clockwise!

				OpenMesh::HalfedgeHandle incoming_heh = base_mesh_->opposite_halfedge_handle(outgoing_heh);
				assert(base_mesh_->face_handle(incoming_heh) == face_b);
				while (std::find(contact_edges.begin(), contact_edges.end(), base_mesh_->edge_handle(incoming_heh)) == contact_edges.end())
				{
					OpenMesh::FaceHandle current_face = base_mesh_->face_handle(incoming_heh);
					if (current_face.is_valid()) // if the face is valid
					{
						faces_part.insert(current_face.idx()); // add the face to faces_part
					}
					// move to the next halfedge in a smart way
					OpenMesh::HalfedgeHandle next_heh = base_mesh_->next_halfedge_handle(incoming_heh);
					OpenMesh::HalfedgeHandle clockwise_heh = base_mesh_->opposite_halfedge_handle(next_heh);
					incoming_heh = clockwise_heh;
				}

			}

			// --------------------------------------------------------------------------------------
			// Relabel faces in face_clusters_redistributed
			// --------------------------------------------------------------------------------------

			int num_parts = face_clusters_redistributed.size();
			std::unordered_map<int, int> part_to_cluster_map;
			for (int iCluster = 0; iCluster < num_parts; ++iCluster)
			{
				const auto& cluster = face_clusters_redistributed[iCluster];
				if (cluster.face_ids_.size() != 1) {
					cout << "!!!!!!!!!!!!!!!!!!ERROR!!!!!!!!!!!!!: RedistributeFaces::Redistribute_1Ring: face_ids_ size is not 1!" << endl;
					continue;
				}
				int part_id = cluster.space_ids_[0];
				part_to_cluster_map[part_id] = iCluster; // map part id to cluster id
			}

			// Relabel faces 
			// remove all the faces_part in part_selected, add them to the other part
			int selected_cluster_id = part_to_cluster_map[part_selected[iEdge]];
			int other_part_id = (part_selected[iEdge] == smaller_part_id) ? larger_part_id : smaller_part_id; // the other part id
			int other_cluster_id = part_to_cluster_map[other_part_id]; // the other cluster id
			vector<int>& faces_selected = face_clusters_redistributed[selected_cluster_id].face_ids_[0];
			vector<int>& faces_other = face_clusters_redistributed[other_cluster_id].face_ids_[0];


			//cout << "On contact pair " << smaller_part_id << " - " << larger_part_id
			//	<< ", selected cluster id: " << selected_cluster_id
			//	<< ", other cluster id: " << other_cluster_id
			//	<< ", faces_selected size: " << faces_selected.size()
			//	<< ", faces_other size: " << faces_other.size() << endl;
			// add the faces_part to the other part
			for (const auto& f : faces_part)
			{
				if (std::find(faces_other.begin(), faces_other.end(), f) == faces_other.end()) // if the face is not already in faces1
				{
					faces_other.push_back(f); // add the face to faces_other
					//cout << "================add face " << f << " to other part " << other_part_id << endl;
				}
			}
			// remove all the faces_part in face_clusters_redistributed[cluster_id1].face_ids_[0]
			// std::remove_if reorders faces_selected so that all elements not found in faces_part stay at the beginning.
			// The lambda[&](int val) checks if val exists in faces_part by using unordered_set::count.
			//	erase() trims off the trailing, now - unused portion of the vector.
			for (const auto& f : faces_part) {
				cout << f << " ";
			}
			faces_selected.erase(
				std::remove_if(faces_selected.begin(), faces_selected.end(),
					[&](int val) { return faces_part.count(val) > 0; }),
				faces_selected.end());
			cout << endl;
		}




	}
}

void RedistributeFaces::RedistributeBySwap_1Ring_Old(vector<FaceCluster::ClusterInfo>& _redistributed, vector<vector<OpenMesh::EdgeHandle>>& _key_edges,
	RenderElements* _render, bool _debug)
{
	const int k_ring = 1;

	// redistribute key contact pair 1 ring faces one by one
	_redistributed = *original_face_cluster_;
	vector<FaceCluster::ClusterInfo>& face_clusters_redistributed = _redistributed;
	_key_edges.clear();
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

		cout << "number of contact edges: " << contact_info.contact_edges.size() << endl;

		// ------------------------------------------------------------------------------------------
		// select two vertices on the contact edges, 
		// select for each vertex, two edges, one on each side of the contact edge (part1 and part2)
		// TODO new idea: select the one-third and two-thirds vertices on the contact edges, should be simple and effective
		// TODO allow to select the two edges on each side of the contact edge
		// ------------------------------------------------------------------------------------------
		// edges that cannot be taken: the contact edges and the neighbor edges of two end vertices of the contact polyline
		// build some datastructure to store the edges that cannot be taken, when we choose edges for redistribution, detect if the edge is in this datastructure
		unordered_set<OpenMesh::EdgeHandle> forbidden_edges;
		// Add contact edges to forbidden edges  
		for (const auto& edge : contact_info.contact_edges)
		{
			forbidden_edges.insert(base_mesh_->edge_handle(edge));
		}
		vector<OpenMesh::VertexHandle> end_vertices{ base_mesh_->from_vertex_handle(contact_info.contact_edges[0]), base_mesh_->to_vertex_handle(contact_info.contact_edges.back()) };
		// from all the outgoing edges of the end vertices, add them to forbidden edges, it doesn't matter if the edge is in other unrelated parts
		for (const auto& vertex : end_vertices)
		{
			for (const auto& heh : base_mesh_->voh_range(vertex)) // vertex outgoing halfedges
			{
				forbidden_edges.insert(base_mesh_->edge_handle(heh));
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

		// for each vertex, find the optimal choice of two edges, 
		// give each vertex a measure (sum of each edge measure)
		Eigen::Vector3d relative_velocity;
		part_graph_->GetRelativeVelocity(smaller_part_id, larger_part_id, relative_velocity);
		vector<double> vertex_measures_part1(contact_vertices.size(), -1.0);// contact_vertices.size() == contact_info.contact_edges.size() - 1
		vector<double> vertex_measures_part2(contact_vertices.size(), -1.0);// contact_vertices.size() == contact_info.contact_edges.size() - 1
		vector<OpenMesh::EdgeHandle> best_edges_part1(contact_vertices.size());
		vector<OpenMesh::EdgeHandle> best_edges_part2(contact_vertices.size());
		for (int iVertex = 0; iVertex < contact_vertices.size(); ++iVertex)
		{
			const auto& vertex = contact_vertices[iVertex];
			OpenMesh::VertexHandle current_v = vertex;
			double max_measure_part1 = -1.0;
			double max_measure_part2 = -1.0;

			// find the best edge for the current vertex in part 1
			FindBestEdge(forbidden_edges, relative_velocity, neighbor_edges_part1[iVertex],
				best_edges_part1[iVertex], max_measure_part1);
			// find the best edge for the current vertex in part 2
			FindBestEdge(forbidden_edges, relative_velocity, neighbor_edges_part2[iVertex],
				best_edges_part2[iVertex], max_measure_part2);
			if (max_measure_part1 < 0.0 || max_measure_part2 < 0.0)
			{
				cout << "WARNING: RedistributeFaces::Redistribute_1Ring: no valid neighbor edge found for vertex " << current_v.idx() << endl;
				continue; // skip this vertex if no valid edges found
			}
			// calculate the measure for the current vertex
			vertex_measures_part1[iVertex] = max_measure_part1;
			vertex_measures_part2[iVertex] = max_measure_part2;
		}

		// find the top two vertices with the largest measures
		// find the top two vertices with the largest measures
		vector<int> top_two_indices1; // for vertex_measures, indices of the top two vertices with the largest measures
		if (vertex_measures_part1.size() < 2)
		{
			cout << "WARNING: RedistributeFaces::Redistribute_1Ring: not enough vertices to redistribute faces." << endl;
			continue; // skip this contact pair if not enough vertices
		}
		vector<double> vertex_measures_copy = vertex_measures_part1; // copy of vertex measures to find the top two vertices
		for (int i = 0; i < 2; ++i) // find the top two vertices
		{
			double max_measure = -1.0;
			int max_index = -1;
			for (int j = 0; j < vertex_measures_copy.size(); ++j)
			{
				if (vertex_measures_copy[j] > max_measure)
				{
					max_measure = vertex_measures_copy[j];
					max_index = j;
				}
			}
			if (max_index == -1) // no valid vertex found
			{
				cout << "WARNING: RedistributeFaces::Redistribute_1Ring: no valid vertex found for redistribution." << endl;
				break; // break if no valid vertex found
			}
			top_two_indices1.push_back(max_index);
			vertex_measures_copy[max_index] = -1.0; // mark this vertex as used
		}
		vector<int> top_two_indices2; // for vertex_measures, indices of the top two vertices with the largest measures
		if (vertex_measures_part2.size() < 2)
		{
			cout << "WARNING: RedistributeFaces::Redistribute_1Ring: not enough vertices to redistribute faces." << endl;
			continue; // skip this contact pair if not enough vertices
		}
		vertex_measures_copy = vertex_measures_part2; // copy of vertex measures to find the top two vertices
		for (int i = 0; i < 2; ++i) // find the top two vertices
		{
			double max_measure = -1.0;
			int max_index = -1;
			for (int j = 0; j < vertex_measures_copy.size(); ++j)
			{
				if (vertex_measures_copy[j] > max_measure)
				{
					max_measure = vertex_measures_copy[j];
					max_index = j;
				}
			}
			if (max_index == -1) // no valid vertex found
			{
				cout << "WARNING: RedistributeFaces::Redistribute_1Ring: no valid vertex found for redistribution." << endl;
				break; // break if no valid vertex found
			}
			top_two_indices2.push_back(max_index);
			vertex_measures_copy[max_index] = -1.0; // mark this vertex as used
		}
		// compare which pair of top two indices is better, we will use the one with the larger sum of measures
		double sum_measure_part1 = vertex_measures_part1[top_two_indices1[0]] + vertex_measures_part1[top_two_indices1[1]];
		double sum_measure_part2 = vertex_measures_part2[top_two_indices2[0]] + vertex_measures_part2[top_two_indices2[1]];
		vector<int> top_two_indices; // indices of the top two vertices with the largest measures
		int part_selected = -1;
		if (sum_measure_part1 >= sum_measure_part2) // use part 1 edges
		{
			top_two_indices = top_two_indices1;
			part_selected = smaller_part_id; // part 1 is selected
		}
		else // use part 2 edges
		{
			top_two_indices = top_two_indices2;
			part_selected = larger_part_id; // part 2 is selected
		}

		if (_render != nullptr && 0)
		{
			// add the edge to render
			Eigen::Vector3d color;// random color for every different pair of contact
			color << static_cast<double>(rand()) / RAND_MAX, static_cast<double>(rand()) / RAND_MAX, static_cast<double>(rand()) / RAND_MAX;
			for (int i = 0; i < top_two_indices.size(); ++i)
			{
				int index = top_two_indices[i];
				const auto& vertex = contact_vertices[index];
				const auto& best_edge_part1 = best_edges_part1[index];
				const auto& best_edge_part2 = best_edges_part2[index];
				// render the edges
				// convert edge to halfedge
				OpenMesh::HalfedgeHandle heh_part1 = base_mesh_->halfedge_handle(best_edge_part1, 0);
				OpenMesh::HalfedgeHandle heh_part2 = base_mesh_->halfedge_handle(best_edge_part2, 0);
				Eigen::Vector3d edge_point1_part1(base_mesh_->point(base_mesh_->from_vertex_handle(heh_part1))[0],
					base_mesh_->point(base_mesh_->from_vertex_handle(heh_part1))[1],
					base_mesh_->point(base_mesh_->from_vertex_handle(heh_part1))[2]);
				Eigen::Vector3d edge_point2_part1(base_mesh_->point(base_mesh_->to_vertex_handle(heh_part1))[0],
					base_mesh_->point(base_mesh_->to_vertex_handle(heh_part1))[1],
					base_mesh_->point(base_mesh_->to_vertex_handle(heh_part1))[2]);
				Eigen::Vector3d edge_point1_part2(base_mesh_->point(base_mesh_->from_vertex_handle(heh_part2))[0],
					base_mesh_->point(base_mesh_->from_vertex_handle(heh_part2))[1],
					base_mesh_->point(base_mesh_->from_vertex_handle(heh_part2))[2]);
				Eigen::Vector3d edge_point2_part2(base_mesh_->point(base_mesh_->to_vertex_handle(heh_part2))[0],
					base_mesh_->point(base_mesh_->to_vertex_handle(heh_part2))[1],
					base_mesh_->point(base_mesh_->to_vertex_handle(heh_part2))[2]);
				_render->AddEdge(edge_point1_part1, edge_point2_part1, color); // part 1 edge
				_render->AddEdge(edge_point1_part2, edge_point2_part2, color); // part 2 edge
			}
		}


		// ---------------------------------------------------------------------------------------------
		// redistribute faces for the top two vertices
		// ---------------------------------------------------------------------------------------------
		// Get the two selected vertices and their best edges
		OpenMesh::VertexHandle vtx1 = contact_vertices[top_two_indices[0]];
		OpenMesh::VertexHandle vtx2 = contact_vertices[top_two_indices[1]];
		std::vector<OpenMesh::HalfedgeHandle> contact_subpath = ExtractContactSubPath(
			contact_info.contact_edges, vtx1, vtx2, *base_mesh_);

		// Convert to edge handles for polyline_edges set
		// add the selected edges
		OpenMesh::EdgeHandle edge1 = (part_selected == smaller_part_id) ? best_edges_part1[top_two_indices[0]] : best_edges_part2[top_two_indices[0]];
		OpenMesh::EdgeHandle edge2 = (part_selected == smaller_part_id) ? best_edges_part1[top_two_indices[1]] : best_edges_part2[top_two_indices[1]];
		_key_edges.push_back({ edge1, edge2 });

		// prepare infos
		std::unordered_set<int> faces_part;// this is to store the faces that will be put from part_selected to the other part
		vector<OpenMesh::VertexHandle> selected_vertices{ vtx1, vtx2 };
		unordered_set<OpenMesh::EdgeHandle> contact_edges;
		for (const auto& edge : contact_info.contact_edges)
		{
			contact_edges.insert(base_mesh_->edge_handle(edge));
		}
		for (int iEdge = 0; iEdge < 2; ++iEdge)
		{
			// -------------------------------------------------------------------------------------------
			// for a key edge, decide which side should be which part
			// we check bisector contact normal dot penrose normal, 
			// the positive dot product result indicates the correct direction of the bisector contact normal,
			// and thus indicate which side should be which part
			// -------------------------------------------------------------------------------------------

			const OpenMesh::EdgeHandle& eh = _key_edges.back()[iEdge];
			const OpenMesh::VertexHandle& vtx = selected_vertices[iEdge];
			OpenMesh::HalfedgeHandle outgoing_heh = base_mesh_->halfedge_handle(eh, 0);// initialize outgoing halfedge
			if (base_mesh_->to_vertex_handle(outgoing_heh) == vtx) // this is not the outgoing one, reverse it
			{
				outgoing_heh = base_mesh_->opposite_halfedge_handle(outgoing_heh);
			}

			// get the bisector offset vector (negative of average of two faces normals)
			Eigen::Vector3d bisector_offset;
			OpenMesh::FaceHandle face_a = base_mesh_->face_handle(outgoing_heh);
			OpenMesh::FaceHandle face_b = base_mesh_->opposite_face_handle(outgoing_heh);
			if (!face_a.is_valid() || !face_b.is_valid()) {
				cout << "WARNING: RedistributeFaces::RedistributeBySwap_1Ring: Invalid face handle for edge " << eh.idx() << endl;
				continue; // skip this edge if the face handle is invalid
			}
			const auto& normal_a = base_mesh_->normal(face_a);
			const auto& normal_b = base_mesh_->normal(face_b);
			bisector_offset = -(Eigen::Vector3d(normal_a[0], normal_a[1], normal_a[2]) +
				Eigen::Vector3d(normal_b[0], normal_b[1], normal_b[2])).normalized();

			// get the bisector contact normal
			Eigen::Vector3d bisector_contact_normal;// point from face_b to face_a
			Eigen::Vector3d outgoing_heh_vector(
				base_mesh_->point(base_mesh_->to_vertex_handle(outgoing_heh))[0] - base_mesh_->point(base_mesh_->from_vertex_handle(outgoing_heh))[0],
				base_mesh_->point(base_mesh_->to_vertex_handle(outgoing_heh))[1] - base_mesh_->point(base_mesh_->from_vertex_handle(outgoing_heh))[1],
				base_mesh_->point(base_mesh_->to_vertex_handle(outgoing_heh))[2] - base_mesh_->point(base_mesh_->from_vertex_handle(outgoing_heh))[2]);
			bisector_contact_normal = outgoing_heh_vector.cross(bisector_offset).normalized();

			// get the penrose contact normal
			const Eigen::Vector3d& penrose_normal = penrose_normal_[iContact];

			double dot_product = bisector_contact_normal.dot(penrose_normal);
			// if (dot_product > 0.0)  
			//		//face_b to face_a should be part_id1 to part_id2
			//		if (part_selected == part_id1)
			//			*face_a* is the one that should be changed from the part_selected to the other part(part_id2)
			//		else if (part_selected == part_id2)
			//			*face_b* is the one that should be changed from the part_selected to the other part(part_id1)
			// else (dot_product < 0.0)
			//		//face_b to face_a should be part_id2 to part_id1
			//		if (part_selected == part_id1)
			//			*face_b* is the one that should be changed from the part_selected to the other part(part_id2)
			//      else if (part_selected == part_id2)
			//			*face_a* is the one that should be changed from the part_selected to the other part(part_id1)		
			// Notice that we can combine the four cases into two cases
			// -------------------------------------------------------------------------------------------
			// redistribute faces (fill faces_part)
			// -------------------------------------------------------------------------------------------
			if (((dot_product > 0.0) && (part_selected == part_id1))
				|| ((dot_product <= 0.0) && (part_selected == part_id2)))
			{
				// face_a is the one that should be changed from the part_selected to the other part
				// start from outgoing_heh,
				// iterate outgoing halfedges of vertex vtx counterclockwise, 
				// set the adjacent faces to faces_part, until we reach the contact edges

				OpenMesh::HalfedgeHandle heh = outgoing_heh;
				assert(base_mesh_->face_handle(heh) == face_a);
				while (std::find(contact_edges.begin(), contact_edges.end(), base_mesh_->edge_handle(heh)) == contact_edges.end())
				{
					OpenMesh::FaceHandle current_face = base_mesh_->face_handle(heh);
					if (current_face.is_valid()) // if the face is valid
					{
						faces_part.insert(current_face.idx()); // add the face to faces_part
					}
					// move to the next halfedge in a smart way
					OpenMesh::HalfedgeHandle previous_heh = base_mesh_->prev_halfedge_handle(heh);
					OpenMesh::HalfedgeHandle counterclockwise_heh = base_mesh_->opposite_halfedge_handle(previous_heh);
					heh = counterclockwise_heh;
				}

			}
			else
			{
				// face_b to face_a should be part_id2 to part_id1
				// iterate incoming heh clockwise!

				OpenMesh::HalfedgeHandle incoming_heh = base_mesh_->opposite_halfedge_handle(outgoing_heh);
				assert(base_mesh_->face_handle(incoming_heh) == face_b);
				while (std::find(contact_edges.begin(), contact_edges.end(), base_mesh_->edge_handle(incoming_heh)) == contact_edges.end())
				{
					OpenMesh::FaceHandle current_face = base_mesh_->face_handle(incoming_heh);
					if (current_face.is_valid()) // if the face is valid
					{
						faces_part.insert(current_face.idx()); // add the face to faces_part
					}
					// move to the next halfedge in a smart way
					OpenMesh::HalfedgeHandle next_heh = base_mesh_->next_halfedge_handle(incoming_heh);
					OpenMesh::HalfedgeHandle clockwise_heh = base_mesh_->opposite_halfedge_handle(next_heh);
					incoming_heh = clockwise_heh;
				}

			}
		}



		// Relabel faces in face_clusters_redistributed
		int num_parts = face_clusters_redistributed.size();
		std::unordered_map<int, int> part_to_cluster_map;
		for (int iCluster = 0; iCluster < num_parts; ++iCluster)
		{
			const auto& cluster = face_clusters_redistributed[iCluster];
			if (cluster.face_ids_.size() != 1) {
				cout << "!!!!!!!!!!!!!!!!!!ERROR!!!!!!!!!!!!!: RedistributeFaces::Redistribute_1Ring: face_ids_ size is not 1!" << endl;
				continue;
			}
			int part_id = cluster.space_ids_[0];
			part_to_cluster_map[part_id] = iCluster; // map part id to cluster id
		}

		// Relabel faces 
		// remove all the faces_part in part_selected, add them to the other part
		int selected_cluster_id = part_to_cluster_map[part_selected];
		int other_part_id = (part_selected == smaller_part_id) ? larger_part_id : smaller_part_id; // the other part id
		int other_cluster_id = part_to_cluster_map[other_part_id]; // the other cluster id
		vector<int>& faces_selected = face_clusters_redistributed[selected_cluster_id].face_ids_[0];
		vector<int>& faces_other = face_clusters_redistributed[other_cluster_id].face_ids_[0];


		//cout << "On contact pair " << smaller_part_id << " - " << larger_part_id
		//	<< ", selected cluster id: " << selected_cluster_id
		//	<< ", other cluster id: " << other_cluster_id
		//	<< ", faces_selected size: " << faces_selected.size()
		//	<< ", faces_other size: " << faces_other.size() << endl;
		// add the faces_part to the other part
		for (const auto& f : faces_part)
		{
			if (std::find(faces_other.begin(), faces_other.end(), f) == faces_other.end()) // if the face is not already in faces1
			{
				faces_other.push_back(f); // add the face to faces_other
				//cout << "================add face " << f << " to other part " << other_part_id << endl;
			}
		}
		// remove all the faces_part in face_clusters_redistributed[cluster_id1].face_ids_[0]
		// std::remove_if reorders faces_selected so that all elements not found in faces_part stay at the beginning.
		// The lambda[&](int val) checks if val exists in faces_part by using unordered_set::count.
		//	erase() trims off the trailing, now - unused portion of the vector.
		for (const auto& f : faces_part) {
			cout << f << " ";
		}
		faces_selected.erase(
			std::remove_if(faces_selected.begin(), faces_selected.end(),
				[&](int val) { return faces_part.count(val) > 0; }),
			faces_selected.end());
		cout << endl;
	}
}

void RedistributeFaces::Redistribute_1Ring(vector<FaceCluster::ClusterInfo>& _redistributed, vector<vector<OpenMesh::EdgeHandle>>& _key_edges,
	RenderElements* _render, bool _debug)
{
	const int k_ring = 1;

	// redistribute key contact pair 1 ring faces one by one
	_redistributed = *original_face_cluster_;
	vector<FaceCluster::ClusterInfo>& face_clusters_redistributed = _redistributed;
	_key_edges.clear();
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

		cout << "number of contact edges: " << contact_info.contact_edges.size() << endl;

		// ------------------------------------------------------------------------------------------
		// select two vertices on the contact edges, 
		// select for each vertex, two edges, one on each side of the contact edge (part1 and part2)
		// ------------------------------------------------------------------------------------------
		// edges that cannot be taken: the contact edges and the neighbor edges of two end vertices of the contact polyline
		// build some datastructure to store the edges that cannot be taken, when we choose edges for redistribution, detect if the edge is in this datastructure
		unordered_set<OpenMesh::EdgeHandle> forbidden_edges;
		// Add contact edges to forbidden edges  
		for (const auto& edge : contact_info.contact_edges)
		{
			forbidden_edges.insert(base_mesh_->edge_handle(edge));
		}
		vector<OpenMesh::VertexHandle> end_vertices{ base_mesh_->from_vertex_handle(contact_info.contact_edges[0]), base_mesh_->to_vertex_handle(contact_info.contact_edges.back()) };
		// from all the outgoing edges of the end vertices, add them to forbidden edges, it doesn't matter if the edge is in other unrelated parts
		for (const auto& vertex : end_vertices)
		{
			for (const auto& heh : base_mesh_->voh_range(vertex)) // vertex outgoing halfedges
			{
				forbidden_edges.insert(base_mesh_->edge_handle(heh));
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

		// for each vertex, find the optimal choice of two edges, 
		// give each vertex a measure (sum of each edge measure)
		Eigen::Vector3d relative_velocity;
		part_graph_->GetRelativeVelocity(smaller_part_id, larger_part_id, relative_velocity);
		vector<double> vertex_measures_part1(contact_vertices.size(), -1.0);// contact_vertices.size() == contact_info.contact_edges.size() - 1
		vector<double> vertex_measures_part2(contact_vertices.size(), -1.0);// contact_vertices.size() == contact_info.contact_edges.size() - 1
		vector<OpenMesh::EdgeHandle> best_edges_part1(contact_vertices.size());
		vector<OpenMesh::EdgeHandle> best_edges_part2(contact_vertices.size());
		for (int iVertex = 0; iVertex < contact_vertices.size(); ++iVertex)
		{
			const auto& vertex = contact_vertices[iVertex];
			OpenMesh::VertexHandle current_v = vertex;
			double max_measure_part1 = -1.0;
			double max_measure_part2 = -1.0;

			// find the best edge for the current vertex in part 1
			FindBestEdge(forbidden_edges, relative_velocity, neighbor_edges_part1[iVertex],
				best_edges_part1[iVertex], max_measure_part1);
			// find the best edge for the current vertex in part 2
			FindBestEdge(forbidden_edges, relative_velocity, neighbor_edges_part2[iVertex],
				best_edges_part2[iVertex], max_measure_part2);
			if (max_measure_part1 < 0.0 || max_measure_part2 < 0.0)
			{
				cout << "WARNING: RedistributeFaces::Redistribute_1Ring: no valid neighbor edge found for vertex " << current_v.idx() << endl;
				continue; // skip this vertex if no valid edges found
			}
			// calculate the measure for the current vertex
			vertex_measures_part1[iVertex] = max_measure_part1;
			vertex_measures_part2[iVertex] = max_measure_part2;
		}

		// find the top two vertices with the largest measures
		// find the top two vertices with the largest measures
		vector<int> top_two_indices1; // for vertex_measures, indices of the top two vertices with the largest measures
		if (vertex_measures_part1.size() < 2)
		{
			cout << "WARNING: RedistributeFaces::Redistribute_1Ring: not enough vertices to redistribute faces." << endl;
			continue; // skip this contact pair if not enough vertices
		}
		vector<double> vertex_measures_copy = vertex_measures_part1; // copy of vertex measures to find the top two vertices
		for (int i = 0; i < 2; ++i) // find the top two vertices
		{
			double max_measure = -1.0;
			int max_index = -1;
			for (int j = 0; j < vertex_measures_copy.size(); ++j)
			{
				if (vertex_measures_copy[j] > max_measure)
				{
					max_measure = vertex_measures_copy[j];
					max_index = j;
				}
			}
			if (max_index == -1) // no valid vertex found
			{
				cout << "WARNING: RedistributeFaces::Redistribute_1Ring: no valid vertex found for redistribution." << endl;
				break; // break if no valid vertex found
			}
			top_two_indices1.push_back(max_index);
			vertex_measures_copy[max_index] = -1.0; // mark this vertex as used
		}
		vector<int> top_two_indices2; // for vertex_measures, indices of the top two vertices with the largest measures
		if (vertex_measures_part2.size() < 2)
		{
			cout << "WARNING: RedistributeFaces::Redistribute_1Ring: not enough vertices to redistribute faces." << endl;
			continue; // skip this contact pair if not enough vertices
		}
		vertex_measures_copy = vertex_measures_part2; // copy of vertex measures to find the top two vertices
		for (int i = 0; i < 2; ++i) // find the top two vertices
		{
			double max_measure = -1.0;
			int max_index = -1;
			for (int j = 0; j < vertex_measures_copy.size(); ++j)
			{
				if (vertex_measures_copy[j] > max_measure)
				{
					max_measure = vertex_measures_copy[j];
					max_index = j;
				}
			}
			if (max_index == -1) // no valid vertex found
			{
				cout << "WARNING: RedistributeFaces::Redistribute_1Ring: no valid vertex found for redistribution." << endl;
				break; // break if no valid vertex found
			}
			top_two_indices2.push_back(max_index);
			vertex_measures_copy[max_index] = -1.0; // mark this vertex as used
		}
		// compare which pair of top two indices is better, we will use the one with the larger sum of measures
		double sum_measure_part1 = vertex_measures_part1[top_two_indices1[0]] + vertex_measures_part1[top_two_indices1[1]];
		double sum_measure_part2 = vertex_measures_part2[top_two_indices2[0]] + vertex_measures_part2[top_two_indices2[1]];
		vector<int> top_two_indices; // indices of the top two vertices with the largest measures
		int part_selected = -1;
		if (sum_measure_part1 >= sum_measure_part2) // use part 1 edges
		{
			top_two_indices = top_two_indices1;
			part_selected = smaller_part_id; // part 1 is selected
		}
		else // use part 2 edges
		{
			top_two_indices = top_two_indices2;
			part_selected = larger_part_id; // part 2 is selected
		}

		if (_render != nullptr && 0)
		{
			// add the edge to render
			Eigen::Vector3d color;// random color for every different pair of contact
			color << static_cast<double>(rand()) / RAND_MAX, static_cast<double>(rand()) / RAND_MAX, static_cast<double>(rand()) / RAND_MAX;
			for (int i = 0; i < top_two_indices.size(); ++i)
			{
				int index = top_two_indices[i];
				const auto& vertex = contact_vertices[index];
				const auto& best_edge_part1 = best_edges_part1[index];
				const auto& best_edge_part2 = best_edges_part2[index];
				// render the edges
				// convert edge to halfedge
				OpenMesh::HalfedgeHandle heh_part1 = base_mesh_->halfedge_handle(best_edge_part1, 0);
				OpenMesh::HalfedgeHandle heh_part2 = base_mesh_->halfedge_handle(best_edge_part2, 0);
				Eigen::Vector3d edge_point1_part1(base_mesh_->point(base_mesh_->from_vertex_handle(heh_part1))[0],
					base_mesh_->point(base_mesh_->from_vertex_handle(heh_part1))[1],
					base_mesh_->point(base_mesh_->from_vertex_handle(heh_part1))[2]);
				Eigen::Vector3d edge_point2_part1(base_mesh_->point(base_mesh_->to_vertex_handle(heh_part1))[0],
					base_mesh_->point(base_mesh_->to_vertex_handle(heh_part1))[1],
					base_mesh_->point(base_mesh_->to_vertex_handle(heh_part1))[2]);
				Eigen::Vector3d edge_point1_part2(base_mesh_->point(base_mesh_->from_vertex_handle(heh_part2))[0],
					base_mesh_->point(base_mesh_->from_vertex_handle(heh_part2))[1],
					base_mesh_->point(base_mesh_->from_vertex_handle(heh_part2))[2]);
				Eigen::Vector3d edge_point2_part2(base_mesh_->point(base_mesh_->to_vertex_handle(heh_part2))[0],
					base_mesh_->point(base_mesh_->to_vertex_handle(heh_part2))[1],
					base_mesh_->point(base_mesh_->to_vertex_handle(heh_part2))[2]);
				_render->AddEdge(edge_point1_part1, edge_point2_part1, color); // part 1 edge
				_render->AddEdge(edge_point1_part2, edge_point2_part2, color); // part 2 edge
			}
		}


		// ---------------------------------------------------------------------------------------------
		// redistribute faces for the top two vertices
		// ---------------------------------------------------------------------------------------------

		// Get the two selected vertices and their best edges
		OpenMesh::VertexHandle vtx1 = contact_vertices[top_two_indices[0]];
		OpenMesh::VertexHandle vtx2 = contact_vertices[top_two_indices[1]];
		std::vector<OpenMesh::HalfedgeHandle> contact_subpath = ExtractContactSubPath(
			contact_info.contact_edges, vtx1, vtx2, *base_mesh_);

		// Convert to edge handles for polyline_edges set
		// add the selected edges
		OpenMesh::EdgeHandle edge1 = (part_selected == smaller_part_id) ? best_edges_part1[top_two_indices[0]] : best_edges_part2[top_two_indices[0]];
		OpenMesh::EdgeHandle edge2 = (part_selected == smaller_part_id) ? best_edges_part1[top_two_indices[1]] : best_edges_part2[top_two_indices[1]];
		_key_edges.push_back({ edge1, edge2 });
		std::unordered_set<OpenMesh::EdgeHandle> polyline_edges;
		for (const auto& heh : contact_subpath) {
			polyline_edges.insert(base_mesh_->edge_handle(heh));
		}
		polyline_edges.insert(edge1);
		polyline_edges.insert(edge2);

		if (_render != nullptr && 0)
		{
			// add polyline_edges to render
			Eigen::Vector3d color;// random color for every different pair of contact
			color << static_cast<double>(rand()) / RAND_MAX, static_cast<double>(rand()) / RAND_MAX, static_cast<double>(rand()) / RAND_MAX;
			for (const auto& eh : polyline_edges) {
				OpenMesh::HalfedgeHandle heh = base_mesh_->halfedge_handle(eh, 0);
				Eigen::Vector3d edge_point1(base_mesh_->point(base_mesh_->from_vertex_handle(heh))[0],
					base_mesh_->point(base_mesh_->from_vertex_handle(heh))[1],
					base_mesh_->point(base_mesh_->from_vertex_handle(heh))[2]);
				Eigen::Vector3d edge_point2(base_mesh_->point(base_mesh_->to_vertex_handle(heh))[0],
					base_mesh_->point(base_mesh_->to_vertex_handle(heh))[1],
					base_mesh_->point(base_mesh_->to_vertex_handle(heh))[2]);
				_render->AddEdge(edge_point1, edge_point2, color);
			}

		}


		// Build the region face set
		std::unordered_set<int> region_face_indices;
		for (const auto& faces : contact_info.k_ring_faces) {
			for (const auto& fh : faces) region_face_indices.insert(fh.idx());
		}

		// Pick a seed face for each side (adjacent to two sides of an edge in contact_subpath)
		OpenMesh::FaceHandle seed_a = base_mesh_->face_handle(contact_subpath.front());
		OpenMesh::FaceHandle seed_b = base_mesh_->opposite_face_handle(contact_subpath.front());
		if (!seed_a.is_valid() || !seed_b.is_valid()) {
			std::cout << "WARNING: Could not find seed faces for flood fill." << std::endl;
			continue;
		}
		// check which part is seed1 and seed2 corresponds to
		OpenMesh::FaceHandle seed1;
		OpenMesh::FaceHandle seed2;
		int seed_a_part = -1;
		for (const auto& iFace : contact_info.k_ring_faces_part1[0])
		{
			if (iFace == seed_a)
			{
				seed_a_part = smaller_part_id; // seed_a belongs to smaller_part_id
				break;
			}
		}
		if (seed_a_part == -1) // seed_a belongs to larger_part_id
		{
			seed1 = seed_b;
			seed2 = seed_a; // seed2 is the other seed
		}
		else
		{
			seed1 = seed_a; // seed1 is seed_a
			seed2 = seed_b; // seed2 is seed_b
		}

		// pick THE seed
		OpenMesh::FaceHandle the_seed;
		if (part_selected == smaller_part_id)
		{
			the_seed = seed1; // use seed1 for smaller_part_id
		}
		else
		{
			the_seed = seed2; // use seed2 for larger_part_id
		}

		// Flood fill from seed, using the polyline as a barrier
		std::unordered_set<int> faces_part;
		FloodFillFaces(*base_mesh_, region_face_indices, polyline_edges, the_seed, faces_part);

		// Relabel faces in face_clusters_redistributed
		int num_parts = face_clusters_redistributed.size();
		std::unordered_map<int, int> part_to_cluster_map;
		for (int iCluster = 0; iCluster < num_parts; ++iCluster)
		{
			const auto& cluster = face_clusters_redistributed[iCluster];
			if (cluster.face_ids_.size() != 1) {
				cout << "!!!!!!!!!!!!!!!!!!ERROR!!!!!!!!!!!!!: RedistributeFaces::Redistribute_1Ring: face_ids_ size is not 1!" << endl;
				continue;
			}
			int part_id = cluster.space_ids_[0];
			part_to_cluster_map[part_id] = iCluster; // map part id to cluster id
		}

		// Relabel faces 
		// remove all the faces_part in part_selected, add them to the other part
		int selected_cluster_id = part_to_cluster_map[part_selected];
		int other_part_id = (part_selected == smaller_part_id) ? larger_part_id : smaller_part_id; // the other part id
		int other_cluster_id = part_to_cluster_map[other_part_id]; // the other cluster id
		vector<int>& faces_selected = face_clusters_redistributed[selected_cluster_id].face_ids_[0];
		vector<int>& faces_other = face_clusters_redistributed[other_cluster_id].face_ids_[0];


		// check whether faces_selected and faces_other are disjoint, and whether all faces of region_face_indices is in faces_selected or faces_other
		bool disjoint = std::all_of(faces_selected.begin(), faces_selected.end(),
			[&faces_other](int f) { return std::find(faces_other.begin(), faces_other.end(), f) == faces_other.end(); });
		bool all_in_selected_or_other = std::all_of(region_face_indices.begin(), region_face_indices.end(),
			[&faces_selected, &faces_other](int f) {
				return std::find(faces_selected.begin(), faces_selected.end(), f) != faces_selected.end() ||
					std::find(faces_other.begin(), faces_other.end(), f) != faces_other.end();
			});
		if (!disjoint || !all_in_selected_or_other) {
			cout << "!!!!!!!!!!!!!!!!!!ERROR!!!!!!!!!!!!!: RedistributeFaces::Redistribute_1Ring: faces_selected and faces_other are not disjoint or not all faces of region_face_indices is in faces_selected or faces_other!" << endl;
			continue; // skip this contact pair if the condition is not satisfied
		}

		//cout << "On contact pair " << smaller_part_id << " - " << larger_part_id
		//	<< ", selected cluster id: " << selected_cluster_id
		//	<< ", other cluster id: " << other_cluster_id
		//	<< ", faces_selected size: " << faces_selected.size()
		//	<< ", faces_other size: " << faces_other.size() << endl;
		// add the faces_part to the other part
		for (const auto& f : faces_part)
		{
			if (std::find(faces_other.begin(), faces_other.end(), f) == faces_other.end()) // if the face is not already in faces1
			{
				faces_other.push_back(f); // add the face to faces_other
				//cout << "================add face " << f << " to other part " << other_part_id << endl;
			}
		}
		// remove all the faces_part in face_clusters_redistributed[cluster_id1].face_ids_[0]
		// std::remove_if reorders faces_selected so that all elements not found in faces_part stay at the beginning.
		// The lambda[&](int val) checks if val exists in faces_part by using unordered_set::count.
		//	erase() trims off the trailing, now - unused portion of the vector.
		for (const auto& f : faces_part) {
			cout << f << " ";
		}
		faces_selected.erase(
			std::remove_if(faces_selected.begin(), faces_selected.end(),
				[&](int val) { return faces_part.count(val) > 0; }),
			faces_selected.end());
		cout << endl;
	}
}


void RedistributeFaces::Redistribute_1Ring_Old(RenderElements* _render, bool _debug)
{
	const int k_ring = 1;

	// redistribute key contact pair 1 ring faces one by one
	vector<FaceCluster::ClusterInfo> face_clusters_redistributed = *original_face_cluster_;
	for (int iContact = 0; iContact < key_contact_pairs_->size(); ++iContact)
	{
		const array<int, 2>& contact_pair = key_contact_pairs_->at(iContact);
		int part_id1 = contact_pair[0];
		int part_id2 = contact_pair[1];

		// find contact edges and neighbor indo for this pair
		SurfaceContactInfo find_contact_edges(*base_mesh_, face_clusters_redistributed);

		SurfaceContactInfo::ContactInfo contact_info;
		find_contact_edges.FindPairContactInfo(k_ring, part_id1, part_id2, contact_info);

		// ------------------------------------------------------------------------------------------
		// select two vertices on the contact edges, 
		// select for each vertex, two edges, one on each side of the contact edge (part1 and part2)
		// ------------------------------------------------------------------------------------------
		// edges that cannot be taken: the contact edges and the neighbor edges of two end vertices of the contact polyline
		// build some datastructure to store the edges that cannot be taken, when we choose edges for redistribution, detect if the edge is in this datastructure
		unordered_set<OpenMesh::EdgeHandle> forbidden_edges;
		// Add contact edges to forbidden edges  
		for (const auto& edge : contact_info.contact_edges)
		{
			forbidden_edges.insert(base_mesh_->edge_handle(edge));
		}
		vector<OpenMesh::VertexHandle> end_vertices{ base_mesh_->from_vertex_handle(contact_info.contact_edges[0]), base_mesh_->to_vertex_handle(contact_info.contact_edges.back()) };
		// from all the outgoing edges of the end vertices, add them to forbidden edges, it doesn't matter if the edge is in other unrelated parts
		for (const auto& vertex : end_vertices)
		{
			for (const auto& heh : base_mesh_->voh_range(vertex)) // vertex outgoing halfedges
			{
				forbidden_edges.insert(base_mesh_->edge_handle(heh));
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

		// for each vertex, find the optimal choice of two edges, 
		// give each vertex a measure (sum of each edge measure)
		Eigen::Vector3d relative_velocity;
		part_graph_->GetRelativeVelocity(part_id1, part_id2, relative_velocity);
		vector<double> vertex_measures(contact_vertices.size(), -1.0);// contact_vertices.size() == contact_info.contact_edges.size() - 1
		vector<OpenMesh::EdgeHandle> best_edges_part1(contact_vertices.size());
		vector<OpenMesh::EdgeHandle> best_edges_part2(contact_vertices.size());
		for (int iVertex = 0; iVertex < contact_vertices.size(); ++iVertex)
		{
			const auto& vertex = contact_vertices[iVertex];
			OpenMesh::VertexHandle current_v = vertex;
			double max_measure_part1 = -1.0;
			double max_measure_part2 = -1.0;

			// find the best edge for the current vertex in part 1
			FindBestEdge(forbidden_edges, relative_velocity, neighbor_edges_part1[iVertex],
				best_edges_part1[iVertex], max_measure_part1);
			// find the best edge for the current vertex in part 2
			FindBestEdge(forbidden_edges, relative_velocity, neighbor_edges_part2[iVertex],
				best_edges_part2[iVertex], max_measure_part2);
			if (max_measure_part1 < 0.0 || max_measure_part2 < 0.0)
			{
				cout << "WARNING: RedistributeFaces::Redistribute_1Ring: no valid neighbor edge found for vertex " << current_v.idx() << endl;
				continue; // skip this vertex if no valid edges found
			}
			vertex_measures[iVertex] = max_measure_part1 + max_measure_part2; // sum of measures of two edges
		}

		// find the top two vertices with the largest measures
		vector<int> top_two_indices; // for vertex_measures, indices of the top two vertices with the largest measures
		if (vertex_measures.size() < 2)
		{
			cout << "WARNING: RedistributeFaces::Redistribute_1Ring: not enough vertices to redistribute faces." << endl;
			continue; // skip this contact pair if not enough vertices
		}
		vector<double> vertex_measures_copy = vertex_measures; // copy of vertex measures to find the top two vertices
		for (int i = 0; i < 2; ++i) // find the top two vertices
		{
			double max_measure = -1.0;
			int max_index = -1;
			for (int j = 0; j < vertex_measures_copy.size(); ++j)
			{
				if (vertex_measures_copy[j] > max_measure)
				{
					max_measure = vertex_measures_copy[j];
					max_index = j;
				}
			}
			if (max_index == -1) // no valid vertex found
			{
				cout << "WARNING: RedistributeFaces::Redistribute_1Ring: no valid vertex found for redistribution." << endl;
				break; // break if no valid vertex found
			}
			top_two_indices.push_back(max_index);
			vertex_measures_copy[max_index] = -1.0; // mark this vertex as used
		}

		if (_render != nullptr)
		{
			// add the edge to render
			Eigen::Vector3d color;// random color for every different pair of contact
			color << static_cast<double>(rand()) / RAND_MAX, static_cast<double>(rand()) / RAND_MAX, static_cast<double>(rand()) / RAND_MAX;
			for (int i = 0; i < top_two_indices.size(); ++i)
			{
				int index = top_two_indices[i];
				const auto& vertex = contact_vertices[index];
				const auto& best_edge_part1 = best_edges_part1[index];
				const auto& best_edge_part2 = best_edges_part2[index];
				// render the edges
				// convert edge to halfedge
				OpenMesh::HalfedgeHandle heh_part1 = base_mesh_->halfedge_handle(best_edge_part1, 0);
				OpenMesh::HalfedgeHandle heh_part2 = base_mesh_->halfedge_handle(best_edge_part2, 0);
				Eigen::Vector3d edge_point1_part1(base_mesh_->point(base_mesh_->from_vertex_handle(heh_part1))[0],
					base_mesh_->point(base_mesh_->from_vertex_handle(heh_part1))[1],
					base_mesh_->point(base_mesh_->from_vertex_handle(heh_part1))[2]);
				Eigen::Vector3d edge_point2_part1(base_mesh_->point(base_mesh_->to_vertex_handle(heh_part1))[0],
					base_mesh_->point(base_mesh_->to_vertex_handle(heh_part1))[1],
					base_mesh_->point(base_mesh_->to_vertex_handle(heh_part1))[2]);
				Eigen::Vector3d edge_point1_part2(base_mesh_->point(base_mesh_->from_vertex_handle(heh_part2))[0],
					base_mesh_->point(base_mesh_->from_vertex_handle(heh_part2))[1],
					base_mesh_->point(base_mesh_->from_vertex_handle(heh_part2))[2]);
				Eigen::Vector3d edge_point2_part2(base_mesh_->point(base_mesh_->to_vertex_handle(heh_part2))[0],
					base_mesh_->point(base_mesh_->to_vertex_handle(heh_part2))[1],
					base_mesh_->point(base_mesh_->to_vertex_handle(heh_part2))[2]);
				_render->AddEdge(edge_point1_part1, edge_point2_part1, color); // part 1 edge
				_render->AddEdge(edge_point1_part2, edge_point2_part2, color); // part 2 edge
			}

			// ---------------------------------------------------------------------------------------------
			// redistribute faces for the top two vertices
			// ---------------------------------------------------------------------------------------------

			// NOT FINISHED!!!!!!!!!!!

			// update face_clusters_redistributed for the next iteration
		}
	}
}

double RedistributeFaces::EdgeMeasure(const Eigen::Vector3d& _edge_point1, const Eigen::Vector3d& _edge_point2, const Eigen::Vector3d& _relative_velocity) const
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

void RedistributeFaces::FindBestEdge(const unordered_set<OpenMesh::EdgeHandle>& _forbidden_edges, const Eigen::Vector3d& _relative_velocity,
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
		cout << "WARNING: RedistributeFaces::FindBestEdge: no valid neighbor edge found for vertex " << endl;

		//// print size of edges
		//cout << "Number of neighbor edges: " << _edges.size() << endl;
		//// print the neighbor edges and their measures

		//for (int i = 0; i < neighbor_edge_measures.size(); ++i)
		//{
		//	cout << "Edge " << _edges[i].idx() << ": measure = " << neighbor_edge_measures[i] << endl;
		//}
	}	
}

void RedistributeFaces::SelectVertices(int _num_contact_edges, vector<int>& _selecte_vertices_ids) const
{
	// select the vertices around the one-third and two-thirds of the contact edges
	assert(_num_contact_edges >= 4); // at least 4 contact edges are needed to redistribute faces
	_selecte_vertices_ids.resize(2); // resize to 2, we will select two vertices
	int num_contact_vertices = _num_contact_edges - 1; // contact vertices are the vertices on the contact edges except the end vertices
	if (_num_contact_edges % 2 == 0) // even
	{
		int temp0 = _num_contact_edges / 2;
		int divide_2_ceiling = (temp0 + 1) / 2;// Integer division in C++ truncates toward zero. Adding 1 to a before dividing ensures that odd values round up.

		_selecte_vertices_ids[0] = divide_2_ceiling - 1;
		_selecte_vertices_ids[1] = num_contact_vertices - 1 - _selecte_vertices_ids[0];// the symmetric one
	}
	else // odd
	{
		int temp0 = (_num_contact_edges - 1) / 2;
		int divide_2_ceiling = (temp0 + 1) / 2;

		_selecte_vertices_ids[0] = divide_2_ceiling;
		_selecte_vertices_ids[1] = num_contact_vertices - 1 - _selecte_vertices_ids[0] + 1;// the symmetric one + 1 to separate them
	}
}
