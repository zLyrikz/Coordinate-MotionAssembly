#include "ContactModel.h"
#include "Utility/HelpFunc.h"
#include "Mesh/MeshBoolean.h"
#include <iostream>
//#include <CGAL/intersections.h>
//#include <CGAL/Polygon_mesh_processing/self_intersections.h>
#include <CGAL/Polygon_mesh_processing/corefinement.h>
//#include <CGAL/Polygon_mesh_processing/connected_components.h>
//#include <CGAL/boost/graph/helpers.h>
//#include <boost/functional/hash.hpp>

//#include <unordered_map>
//#include <unordered_set>
//#include <vector>
//#include <queue>
//#include <sstream>
//#include <string>
#include <algorithm>
#include <fstream>
#include <OpenMesh/Core/IO/MeshIO.hh>
namespace PMP = CGAL::Polygon_mesh_processing;


using std::cout;
using std::endl;
using std::ofstream;

namespace {
	// small helper to write a vector to stream
	template<typename T>
	void writeVector(std::ostream& os, const std::vector<T>& v)
	{
		for (size_t i = 0; i < v.size(); ++i)
		{
			if (i) os << " ";
			os << v[i];
		}
		os << "\n";
	}

	void writeVec3(std::ostream& os, const Eigen::Vector3d& v)
	{
		os << v.x() << " " << v.y() << " " << v.z();
	}
	
	// Helper to read whitespace-separated token; skips comments starting with '#'
	bool readline_noncomment(std::istream &in, std::string &line) 
	{
		while (std::getline(in, line)) {
			if (line.size() == 0) continue;
			// skip comment-only lines
			bool only_ws = true;
			for (char c : line) if (!isspace((unsigned char)c)) { only_ws = false; break; }
			if (only_ws) continue;
			return true;
		}
		return false;
	}

	Kernel::Point_3 to_cgal_pt(const Eigen::Vector3d& v) {
		return Kernel::Point_3(v.x(), v.y(), v.z());
	}
	Eigen::Vector3d to_eigen(const Kernel::Point_3& p) {
		return Eigen::Vector3d(p.x(), p.y(), p.z());
	}
	//Eigen::Vector3d to_eigen(const K::Point_3& p) {
	//	return Eigen::Vector3d(p.x(), p.y(), p.z());
	//}
	// convert Vector_3 -> Eigen
	Eigen::Vector3d to_eigen_vector(const Kernel::Vector_3& v) {
		return Eigen::Vector3d(CGAL::to_double(v.x()), CGAL::to_double(v.y()), CGAL::to_double(v.z()));
	}
	//Eigen::Vector3d to_eigen_vector(const K::Vector_3& v) {
	//	return Eigen::Vector3d(CGAL::to_double(v.x()), CGAL::to_double(v.y()), CGAL::to_double(v.z()));
	//}

//// Helpers to create a canonical key for an undirected edge using coordinates
//static std::string edge_key_from_points(const Kernel::Point_3& a, const Kernel::Point_3& b) {
//	std::ostringstream oss;
//	if (a < b) { // operator< for Point_3 exists for lexicographic comparison
//		oss << a << '|' << b;
//	}
//	else {
//		oss << b << '|' << a;
//	}
//	return oss.str();
//}
//
//// 2) Corefine with edge_is_constrained_map for both meshes
//void corefine_and_get_edge_maps(SurfaceMesh& mesh,
//	SurfaceMesh& cutter,
//	std::unordered_map<edge_descriptor, bool>& mesh_edge_map,
//	std::unordered_map<edge_descriptor, bool>& cutter_edge_map)
//{
//	// property maps for mesh and cutter constrained edges
//	auto mesh_pmap = boost::make_assoc_property_map(mesh_edge_map);
//	auto cutter_pmap = boost::make_assoc_property_map(cutter_edge_map);
//
//	PMP::corefine(mesh, cutter,
//		PMP::parameters::edge_is_constrained_map(mesh_pmap),
//		PMP::parameters::edge_is_constrained_map(cutter_pmap));
//	// note: some CGAL versions accept np1,np2 named parameters differently;
//	// if compiler complains, use the two-parameter overload signature:
//	// PMP::corefine(mesh, cutter, PMP::parameters::edge_is_constrained_map(mesh_pmap),
//	//                              PMP::parameters::edge_is_constrained_map(cutter_pmap));
//}
//
//// 3) Extract polylines (chains and loops) from constrained edges on mesh
//std::vector<std::vector<vertex_descriptor>> extract_polylines_from_mesh_edge_map(
//	const SurfaceMesh& mesh,
//	const std::unordered_map<edge_descriptor, bool>& edge_map)
//{
//	// Build adjacency for constrained edges (undirected)
//	std::unordered_map<vertex_descriptor, std::vector<vertex_descriptor>> adj;
//	std::unordered_set<edge_descriptor> constrained_edges;
//	for (edge_descriptor e : edges(mesh)) {
//		auto it = edge_map.find(e);
//		if (it != edge_map.end() && it->second) {
//			constrained_edges.insert(e);
//			halfedge_descriptor h = halfedge(e, mesh);
//			vertex_descriptor u = source(h, mesh);
//			vertex_descriptor v = target(h, mesh);
//			adj[u].push_back(v);
//			adj[v].push_back(u);
//		}
//	}
//
//	// visited edges set (store as pair of vertex ids canonicalized)
//	auto canonical_edge_key = [&](vertex_descriptor a, vertex_descriptor b) {
//		if (a < b) return std::make_pair(a, b);
//		else return std::make_pair(b, a);
//		};
//	std::unordered_set<size_t> visited_pairs;
//	auto hash_pair = [](const std::pair<vertex_descriptor, vertex_descriptor>& p) {
//		std::size_t seed = 0;
//		boost::hash_combine(seed, std::size_t(p.first));
//		boost::hash_combine(seed, std::size_t(p.second));
//		return seed;
//		};
//
//	std::vector<std::vector<vertex_descriptor>> polylines;
//	for (const auto& kv : adj) {
//		vertex_descriptor start_v = kv.first;
//		for (vertex_descriptor neigh : kv.second) {
//			auto key = canonical_edge_key(start_v, neigh);
//			size_t h = hash_pair(key);
//			if (visited_pairs.count(h)) continue;
//
//			// start walking the chain/loop
//			std::vector<vertex_descriptor> chain;
//			vertex_descriptor u = start_v;
//			vertex_descriptor v = neigh;
//
//			// walk backward to maximize contiguous chain start
//			{
//				vertex_descriptor cur = u;
//				vertex_descriptor prev = v;
//				// attempt to backtrack until degree != 2 or loop found
//				while (true) {
//					if (adj[cur].size() != 2) break;
//					vertex_descriptor a = adj[cur][0];
//					vertex_descriptor b = adj[cur][1];
//					vertex_descriptor next = (a == prev) ? b : a;
//					auto pkey = canonical_edge_key(cur, next);
//					size_t ph = hash_pair(pkey);
//					if (visited_pairs.count(ph)) break;
//					prev = cur;
//					cur = next;
//				}
//				u = cur;
//			}
//
//			// Walk forward from u
//			chain.push_back(u);
//			vertex_descriptor cur = u;
//			vertex_descriptor prev = vertex_descriptor(); // invalid
//			while (true) {
//				// find neighbor not equal to prev that is connected by constrained edge
//				vertex_descriptor next_vert = vertex_descriptor();
//				for (vertex_descriptor nb : adj[cur]) {
//					if (nb == prev) continue;
//					next_vert = nb;
//					break;
//				}
//				if (next_vert == vertex_descriptor()) break;
//
//				// mark edge visited
//				auto pkey = canonical_edge_key(cur, next_vert);
//				size_t ph = hash_pair(pkey);
//				if (visited_pairs.count(ph)) break;
//				visited_pairs.insert(ph);
//
//				// advance
//				prev = cur;
//				cur = next_vert;
//				chain.push_back(cur);
//
//				// detect loop closed
//				if (cur == u) break;
//			}
//			polylines.push_back(chain);
//		}
//	}
//	return polylines;
//}
//
//// 4) Choose a closed polygon (loop) from polylines; return vertex list in mesh order
//bool pick_closed_polygon(const std::vector<std::vector<vertex_descriptor>>& polylines,
//	std::vector<vertex_descriptor>& out_polygon)
//{
//	for (const auto& p : polylines) {
//		if (p.size() >= 3 && p.front() == p.back()) {
//			out_polygon = p;
//			return true;
//		}
//		// some implementations produce loop without repeating last vertex
//		if (p.size() >= 3) {
//			// test if last connects back to first via adjacency degree 2 (not checked here)
//			// assume closed if all vertices degree==2 (heuristic)
//			out_polygon = p;
//			// if not explicitly closed, push back first to mark closure
//			if (p.front() != p.back()) out_polygon.push_back(p.front());
//			return true;
//		}
//	}
//	return false;
//}
//
//// 5) Build cutter edge geometry lookup: map from geometric segment string key to pair(edge_descriptor, square_id)
//void build_cutter_edge_lookup(const SurfaceMesh& cutter,
//	const SurfaceMesh& mesh_after_corefine, // not strictly required but kept for clarity
//	std::unordered_map<std::string, std::pair<edge_descriptor, int>>& out_lookup)
//{
//	// read face square id map
//	auto fprop = cutter.property_map<face_descriptor, int>("f:square_id");
//	bool have_fprop = fprop.second;
//	auto fid_map = fprop.first;
//
//	for (edge_descriptor e : edges(cutter)) {
//		halfedge_descriptor h = halfedge(e, cutter);
//		vertex_descriptor va = source(h, cutter);
//		vertex_descriptor vb = target(h, cutter);
//		Kernel::Point_3 A = cutter.point(va);
//		Kernel::Point_3 B = cutter.point(vb);
//		std::string key = edge_key_from_points(A, B);
//
//		// find an incident face with a valid square id
//		int square_id = -1;
//		face_descriptor f1 = face(h, cutter);
//		if (f1 != SurfaceMesh::null_face() && have_fprop) square_id = fid_map[f1];
//		else {
//			face_descriptor f2 = face(opposite(h, cutter), cutter);
//			if (f2 != SurfaceMesh::null_face() && have_fprop) square_id = fid_map[f2];
//		}
//
//		out_lookup.emplace(key, std::make_pair(e, square_id));
//	}
//}
//
//// 6) Map each consecutive polygon edge to a square id by geometric endpoint matching
//std::vector<int> map_polygon_edges_to_square_ids(const SurfaceMesh& mesh,
//	const SurfaceMesh& cutter,
//	const std::vector<vertex_descriptor>& polygon,
//	const std::unordered_map<std::string, std::pair<edge_descriptor, int>>& cutter_lookup)
//{
//	std::vector<int> edge_square_ids;
//	for (std::size_t i = 0; i + 1 < polygon.size(); ++i) {
//		Kernel::Point_3 A = mesh.point(polygon[i]);
//		Kernel::Point_3 B = mesh.point(polygon[i + 1]);
//		std::string key = edge_key_from_points(A, B);
//		auto it = cutter_lookup.find(key);
//		if (it != cutter_lookup.end()) {
//			edge_square_ids.push_back(it->second.second); // may be -1 if unknown
//		}
//		else {
//			edge_square_ids.push_back(-1); // not found; may indicate numerical mismatch
//		}
//	}
//	return edge_square_ids;
//}
//
//// 7) Reorder polygon into segments per square id and compute first_edge vector
//std::vector<int> compute_first_edge_per_square(const std::vector<int>& polygon_edge_square_ids,
//	const std::vector<int>& squares_sequence)
//{
//	// polygon_edge_square_ids[i] gives square id of edge i
//	// squares_sequence is the sequence of square ids in cutter order
//	// We'll produce first_edge: for each index j in squares_sequence, find the first polygon index where polygon_edge_square_ids==squares_sequence[j]
//	std::unordered_map<int, int> first_idx_map; // square_id -> first polygon index
//	for (size_t i = 0; i < polygon_edge_square_ids.size(); ++i) {
//		int sid = polygon_edge_square_ids[i];
//		if (sid == -1) continue;
//		if (first_idx_map.find(sid) == first_idx_map.end()) first_idx_map[sid] = int(i);
//	}
//	std::vector<int> first_edge;
//	first_edge.reserve(squares_sequence.size());
//	for (int sid : squares_sequence) {
//		auto it = first_idx_map.find(sid);
//		if (it != first_idx_map.end()) first_edge.push_back(it->second);
//		else first_edge.push_back(-1); // square not represented in polygon
//	}
//	return first_edge;
//}
//
//// 8) Extract enclosed faces by cutting along polygon edges and finding the connected face component that is bounded by the polygon
//std::unordered_set<face_descriptor> extract_enclosed_faces(const SurfaceMesh& mesh,
//	const std::vector<vertex_descriptor>& polygon)
//{
//	// Build set of polygon edge descriptors (undirected) on mesh
//	std::unordered_set<edge_descriptor> boundary_edges;
//	for (size_t i = 0; i + 1 < polygon.size(); ++i) {
//		vertex_descriptor a = polygon[i], b = polygon[i + 1];
//		pair<halfedge_descriptor,bool> h = halfedge(a, b, mesh);
//		if (h.second == false) {
//			h = halfedge(b, a, mesh);
//			if (h.second == false) continue;
//			boundary_edges.insert(edge(h.first, mesh));
//		}
//		else {
//			boundary_edges.insert(edge(h.first, mesh));
//		}
//	}
//
//	// build face adjacency graph but block crossing boundary edges
//	std::unordered_set<face_descriptor> visited;
//	std::vector<std::unordered_set<face_descriptor>> components;
//
//	for (face_descriptor f : mesh.faces()) {
//		if (visited.count(f)) continue;
//		// BFS
//		std::unordered_set<face_descriptor> comp;
//		std::queue<face_descriptor> q;
//		q.push(f);
//		visited.insert(f);
//		comp.insert(f);
//		while (!q.empty()) {
//			face_descriptor cur = q.front(); q.pop();
//			for (halfedge_descriptor h : halfedges_around_face(halfedge(cur, mesh), mesh)) {
//				edge_descriptor e = edge(h, mesh);
//				// if this is a boundary edge, do not cross it
//				if (boundary_edges.count(e)) continue;
//				face_descriptor opp = face(opposite(h, mesh), mesh);
//				if (opp == SurfaceMesh::null_face()) continue;
//				if (!visited.count(opp)) {
//					visited.insert(opp);
//					comp.insert(opp);
//					q.push(opp);
//				}
//			}
//		}
//		components.push_back(std::move(comp));
//	}
//
//	// Strategy to pick the enclosed component: pick the component which contains at least one face adjacent to polygon and has smallest area
//	auto face_area = [&](face_descriptor f) {
//		std::vector<Kernel::Point_3> pts;
//		for (halfedge_descriptor h : halfedges_around_face(halfedge(f, mesh), mesh)) pts.push_back(mesh.point(target(h, mesh)));
//		// tri fan area
//		double area = 0.0;
//		for (size_t i = 1; i + 1 < pts.size(); ++i) {
//			Kernel::Vector_3 v1 = pts[i] - pts[0];
//			Kernel::Vector_3 v2 = pts[i + 1] - pts[0];
//			Kernel::Vector_3 cr = CGAL::cross_product(v1, v2);
//			area += std::sqrt(cr.squared_length()) * 0.5;
//		}
//		return area;
//		};
//
//	std::unordered_set<face_descriptor> best_comp;
//	double best_area = std::numeric_limits<double>::infinity();
//
//	for (auto& comp : components) {
//		bool adjacent = false;
//		double comp_area = 0.0;
//		for (auto f : comp) {
//			comp_area += face_area(f);
//			// check adjacency to polygon
//		}
//		// check if comp has at least one face adjacent to polygon boundary
//		for (size_t i = 0; i + 1 < polygon.size(); ++i) {
//			vertex_descriptor a = polygon[i], b = polygon[i + 1];
//			pair<halfedge_descriptor,bool> h = halfedge(a, b, mesh);
//			if (h.second == false) h = halfedge(b, a, mesh);
//			if (h.second == false) continue;
//			face_descriptor f_left = face(h.first, mesh);
//			face_descriptor f_right = face(opposite(h.first, mesh), mesh);
//			if (f_left != SurfaceMesh::null_face() && comp.count(f_left)) adjacent = true;
//			if (f_right != SurfaceMesh::null_face() && comp.count(f_right)) adjacent = true;
//			if (adjacent) break;
//		}
//		if (adjacent && comp_area < best_area) {
//			best_area = comp_area;
//			best_comp = comp;
//		}
//	}
//
//	return best_comp;
//}
//
//// 9) Sketch: build bowl mesh by copying top faces and extruding boundary edges per square using provided down directions
//void build_bowl_mesh(const SurfaceMesh& mesh,
//	const std::vector<vertex_descriptor>& polygon,
//	const std::vector<int>& polygon_edge_square_ids,
//	const std::unordered_set<face_descriptor>& enclosed_faces,
//	const std::unordered_map<int, Kernel::Vector_3>& square_down_dirs,
//	SurfaceMesh& out_bowl)
//{
//	// Map original mesh vertex -> new bowl vertex
//	std::unordered_map<vertex_descriptor, vertex_descriptor> vmap;
//
//	// Copy enclosed faces vertices and faces
//	for (face_descriptor f : enclosed_faces) {
//		// collect vertices
//		std::vector<vertex_descriptor> face_verts;
//		for (halfedge_descriptor h : CGAL::halfedges_around_face(halfedge(f, mesh), mesh)) {
//			vertex_descriptor v = target(h, mesh);
//			if (vmap.find(v) == vmap.end()) {
//				vertex_descriptor nv = out_bowl.add_vertex(mesh.point(v));
//				vmap[v] = nv;
//			}
//			face_verts.push_back(vmap[v]);
//		}
//		// add face
//		out_bowl.add_face(face_verts);
//	}
//
//	// For each polygon vertex, ensure it's present in out_bowl
//	for (vertex_descriptor pv : polygon) {
//		if (vmap.find(pv) == vmap.end()) {
//			vertex_descriptor nv = out_bowl.add_vertex(mesh.point(pv));
//			vmap[pv] = nv;
//		}
//	}
//
//	// For each contiguous run on same square, extrude side faces
//	// We'll step through polygon edges and group consecutive edges with the same square id.
//	size_t N = polygon_edge_square_ids.size();
//	size_t idx = 0;
//	while (idx < N) {
//		int sq = polygon_edge_square_ids[idx];
//		if (sq == -1) { ++idx; continue; }
//		size_t start = idx;
//		while (idx < N && polygon_edge_square_ids[idx] == sq) ++idx;
//		size_t end = idx - 1;
//
//		// build side quad faces for edges polygon[start..end]
//		// use the provided down direction for this square id
//		Kernel::Vector_3 down = square_down_dirs.at(sq);
//		for (size_t k = start; k <= end; ++k) {
//			vertex_descriptor va = polygon[k];
//			vertex_descriptor vb = polygon[k + 1];
//			// top vertices in bowl
//			vertex_descriptor tA = vmap[va];
//			vertex_descriptor tB = vmap[vb];
//
//			// create / reuse bottom vertices: tA_down, tB_down
//			// We need a per-original-vertex-and-square mapping if same original vertex belongs to multiple squares
//			// For simplicity use a key (vertex, square)
//			static std::map<std::pair<vertex_descriptor, int>, vertex_descriptor> bottom_map;
//			auto keyA = std::make_pair(va, sq);
//			auto keyB = std::make_pair(vb, sq);
//
//			vertex_descriptor bA, bB;
//			if (bottom_map.find(keyA) == bottom_map.end()) {
//				Kernel::Point_3 p = mesh.point(va) + down;
//				bA = out_bowl.add_vertex(p);
//				bottom_map[keyA] = bA;
//			}
//			else bA = bottom_map[keyA];
//
//			if (bottom_map.find(keyB) == bottom_map.end()) {
//				Kernel::Point_3 p = mesh.point(vb) + down;
//				bB = out_bowl.add_vertex(p);
//				bottom_map[keyB] = bB;
//			}
//			else bB = bottom_map[keyB];
//
//			// add two triangles for quad (tA, tB, bB, bA)
//			std::vector<vertex_descriptor> face1 = { tA, tB, bB };
//			out_bowl.add_face(face1);
//			std::vector<vertex_descriptor> face2 = { tA, bB, bA };
//			out_bowl.add_face(face2);
//		}
//	}
//
//	// Note: this is a simple construction and may produce non-manifold edges if
//	// polygon vertices are shared by adjacent squares; a production-ready implementation
//	// must carefully weld vertices on shared square boundaries and ensure face orientation.
//}
}

ContactModel::ContactModel()
{
	base_surface_ = nullptr;
	part_graph_ = nullptr;
}
ContactModel::ContactModel(const ContactModel& other)
{
	base_surface_ = other.base_surface_;
	is_closed_ = other.is_closed_;
	part_graph_ = other.part_graph_;
	all_contact_pairs_ = other.all_contact_pairs_;
	offset_distance_ = other.offset_distance_;
	plane_center_ = other.plane_center_;
	large_radius_ = other.large_radius_;
	small_radius_ = other.small_radius_;
	upward_offset_max_ = other.upward_offset_max_;

	initial_contact_polyline_ = other.initial_contact_polyline_;
	initial_contact_edges_ = other.initial_contact_edges_;
	full_lengths_ = other.full_lengths_;

	junction_points_ = other.junction_points_;
	contact_polyline_ = other.contact_polyline_;
	// for the start_position and end_position_ pointer, we need to reset it to point to the corresponding initial position in other
	for (size_t i = 0; i < contact_polyline_.size(); i++)
	{
		contact_polyline_[i].start_position_ = &junction_points_[contact_polyline_[i].start_].position_;
		contact_polyline_[i].end_position_ = &junction_points_[contact_polyline_[i].end_].position_;
	}

	part_junction_points_ = other.part_junction_points_;
	part_boundary_ = other.part_boundary_;
	is_part_closed_ = other.is_part_closed_;
}
ContactModel& ContactModel::operator=(const ContactModel& other)
{
	if (this != &other)
	{
		base_surface_ = other.base_surface_;
		is_closed_ = other.is_closed_;
		part_graph_ = other.part_graph_;
		all_contact_pairs_ = other.all_contact_pairs_;
		offset_distance_ = other.offset_distance_;
		plane_center_ = other.plane_center_;
		large_radius_ = other.large_radius_;
		small_radius_ = other.small_radius_;
		upward_offset_max_ = other.upward_offset_max_;

		initial_contact_polyline_ = other.initial_contact_polyline_;
		initial_contact_edges_ = other.initial_contact_edges_;
		full_lengths_ = other.full_lengths_;

		junction_points_ = other.junction_points_;
		contact_polyline_ = other.contact_polyline_;
		// for the start_position and end_position_ pointer, we need to reset it to point to the corresponding initial position in other
		for (size_t i = 0; i < contact_polyline_.size(); i++)
		{
			contact_polyline_[i].start_position_ = &junction_points_[contact_polyline_[i].start_].position_;
			contact_polyline_[i].end_position_ = &junction_points_[contact_polyline_[i].end_].position_;
		}

		part_junction_points_ = other.part_junction_points_;
		part_boundary_ = other.part_boundary_;
		is_part_closed_ = other.is_part_closed_;
	}
	return *this;
}
//ContactModel::ContactModel(OpenPolyMesh* _base_surface, const PartGraph* _part_graph, const vector<array<int, 2>>& _key_contact_pairs, const Eigen::Vector3d& _plane_center)
//{
//	Initialization(_base_surface, _part_graph, _key_contact_pairs, _plane_center);
//}

void ContactModel::Initialization(const OpenPolyMesh* _base_surface, bool _is_closed, const PartGraph* _part_graph, const vector<array<int, 2>>& _key_contact_pairs, const Eigen::Vector3d& _plane_center)
{
	base_surface_ = _base_surface;
	is_closed_ = _is_closed;
	part_graph_ = _part_graph;
	all_contact_pairs_ = _key_contact_pairs;
	plane_center_ = _plane_center;
}

void ContactModel::SetInitialModel(const vector<vector<Eigen::Vector3d>>& _initial_contact_polyline, const vector<vector<OpenMesh::HalfedgeHandle>>& _initial_contact_edges,
	const vector<Eigen::Vector3d>& _initial_junction_points, const vector<vector<int>>& _junction_points_part_indices,
	const vector<vector<int>>& _junction_points_contact_polyline_indices, const vector<vector<bool>>& _is_start_point,
	const vector<int>& _number_key, const vector<vector<bool>>& _key_orientation,
	const vector<vector<double>>& _center_t, double _offset_distance, double _joint_length, RenderElements* _render)
{
	offset_distance_ = _offset_distance;

	{
		initial_contact_polyline_ = _initial_contact_polyline;
		initial_contact_edges_ = _initial_contact_edges;
		// compute full lengths
		full_lengths_.clear();
		full_lengths_.resize(initial_contact_polyline_.size());
		for (size_t i = 0; i < initial_contact_polyline_.size(); i++)
		{
			double length = 0;
			for (size_t j = 0; j < initial_contact_polyline_[i].size() - 1; j++)
			{
				length += (initial_contact_polyline_[i][j + 1] - initial_contact_polyline_[i][j]).norm();
			}
			full_lengths_[i] = length;
		}
	}

	{
		junction_points_.clear();
		junction_points_.resize(_initial_junction_points.size());
		for (size_t i = 0; i < _initial_junction_points.size(); i++)
		{
			junction_points_[i].initial_position_ = _initial_junction_points[i];
			junction_points_[i].part_indices_ = _junction_points_part_indices[i];
			junction_points_[i].contact_polyline_indices_ = _junction_points_contact_polyline_indices[i];
			junction_points_[i].is_start_point_ = _is_start_point[i];

			junction_points_[i].u_ = 0;
			junction_points_[i].v_ = 0;
			junction_points_[i].w_ = 0;
			junction_points_[i].position_ = junction_points_[i].initial_position_;
		}
		// set junction_points_ tangent directions
		// find the base mesh vertex closest to the initial position, and use its normal to find two orthogonal tangent directions
		for (size_t i = 0; i < junction_points_.size(); i++)
		{
			double min_dist = 1e30;
			OpenMesh::VertexHandle closest_vh;
			for (auto vh : base_surface_->vertices())
			{
				Eigen::Vector3d pos(base_surface_->point(vh)[0], base_surface_->point(vh)[1], base_surface_->point(vh)[2]);
				double dist = (pos - junction_points_[i].initial_position_).norm();
				if (dist < min_dist)
				{
					min_dist = dist;
					closest_vh = vh;
				}
			}
			Eigen::Vector3d normal(base_surface_->normal(closest_vh)[0], base_surface_->normal(closest_vh)[1], base_surface_->normal(closest_vh)[2]);
			normal.normalize();
			// find two orthogonal tangent directions
			Eigen::Vector3d tangent1, tangent2;
			if (fabs(normal[0]) < 0.1 && fabs(normal[1]) < 0.1)
			{
				// because normal is close to z axis, use y axis to cross
				tangent1 = normal.cross(Eigen::Vector3d(0, 1, 0)).normalized();
			}
			else
			{
				tangent1 = normal.cross(Eigen::Vector3d(0, 0, 1)).normalized();
			}
			tangent2 = normal.cross(tangent1).normalized();
			junction_points_[i].tangent0_ = tangent1;
			junction_points_[i].tangent1_ = tangent2;
			junction_points_[i].normal_ = normal;
		}
	}

	{
		contact_polyline_.clear();
		contact_polyline_.resize(all_contact_pairs_.size());
		vector<vector<bool>> key_orientation = _key_orientation;
		//if (_number_key.size() > 1 && _number_key[1] == 2)
		//{
		//	//key_orientation[1] = vector<bool>{ true, true /*false*/ /*,false, true*/ };
		//}

		for (size_t i = 0; i < all_contact_pairs_.size(); i++)
		{
			contact_polyline_[i].key_contact_pair_ = all_contact_pairs_[i];
			contact_polyline_[i].num_key_ = _number_key[i];
			contact_polyline_[i].key_orientation_ = key_orientation[i];
			contact_polyline_[i].key_contacts_.clear();
			contact_polyline_[i].key_contacts_.resize(contact_polyline_[i].num_key_);

			// v_rel
			Eigen::Vector3d v_rel(0, 0, 0);
			part_graph_->GetRelativeVelocity(all_contact_pairs_[i][0], all_contact_pairs_[i][1], v_rel);// from part1 to part2
			v_rel.normalize();
			// compute key_contacts_
			for (int iKey = 0; iKey < contact_polyline_[i].num_key_; iKey++)
			{
				contact_polyline_[i].key_contacts_[iKey].relative_velocity_ = v_rel;
				contact_polyline_[i].key_contacts_[iKey].part_from_ = all_contact_pairs_[i][0];
				contact_polyline_[i].key_contacts_[iKey].part_to_ = all_contact_pairs_[i][1];

				contact_polyline_[i].key_contacts_[iKey].l_up_ = 0.0;//-0.05// _offset_distance;
				contact_polyline_[i].key_contacts_[iKey].l_down_ = _offset_distance;// _offset_distance / 1.5;

				contact_polyline_[i].key_contacts_[iKey].l_forward_ = _joint_length / 2.0;
				contact_polyline_[i].key_contacts_[iKey].l_back_ = _joint_length / 2.0;
				contact_polyline_[i].key_contacts_[iKey].angle_ = 0.0;

				double offset_up_down = 0.0;
				UpdateKeyContactCenterNAxis_NotEvenUpdateItself(i, iKey, _center_t[i][iKey], offset_up_down);

				contact_polyline_[i].key_contacts_[iKey].UpdateSquareInfos();
			}

			// compute start_ and end_
			{
				vector<int> polyline_junction_indices;
				for (size_t j = 0; j < junction_points_.size(); j++)
				{
					for (size_t k = 0; k < junction_points_[j].contact_polyline_indices_.size(); k++)
					{
						if (junction_points_[j].contact_polyline_indices_[k] == i)
						{
							polyline_junction_indices.push_back(j);
							break;
						}
					}
				}
				assert(polyline_junction_indices.size() >= 2);
				// find which two junction points are the start and end
				const Eigen::Vector3d& start_pos = initial_contact_polyline_[i][0];
				const Eigen::Vector3d& end_pos = initial_contact_polyline_[i].back();
				for (size_t j = 0; j < polyline_junction_indices.size(); j++)
				{
					int jp_idx = polyline_junction_indices[j];
					double dist_to_start = (junction_points_[jp_idx].initial_position_ - start_pos).norm();
					double dist_to_end = (junction_points_[jp_idx].initial_position_ - end_pos).norm();
					if (dist_to_start < 1e-6)
					{
						contact_polyline_[i].start_ = jp_idx;
						contact_polyline_[i].start_position_ = &junction_points_[jp_idx].position_;
					}
					if (dist_to_end < 1e-6)
					{
						contact_polyline_[i].end_ = jp_idx;
						contact_polyline_[i].end_position_ = &junction_points_[jp_idx].position_;
					}
				}
			}

		}
		UpdateContactPolylines_DefaultOffsetDirection();

	}

	// compute part_junction_points_
	part_junction_points_.clear();
	part_junction_points_.resize(part_graph_->GetPartNum());
	for (size_t i = 0; i < junction_points_.size(); i++)
	{
		for (size_t j = 0; j < junction_points_[i].part_indices_.size(); j++)
		{
			int part_index = junction_points_[i].part_indices_[j];
			part_junction_points_[part_index].push_back(i);
		}
	}
	////add all the junction points of part 1 to render
	//for (size_t j = 0; j < part_junction_points_[1].size(); j++)
	//{
	//	int jp_index = part_junction_points_[1][j];
	//	_render->AddPoint(junction_points_[jp_index].position_, Eigen::Vector3d(1,0.0,0));
	//}
	//// add all the contact polylines of part 1 to render
	//for (size_t i = 0; i < contact_polyline_.size(); i++)
	//{
	//	if (all_contact_pairs_[i][0] == 1 || all_contact_pairs_[i][1] == 1)
	//	{
	//		vector<array<Eigen::Vector3d, 2>> key_lines = contact_polyline_[i].key_lines_;
	//		_render->AddEdge(*contact_polyline_[i].start_position_, key_lines[0][0], Eigen::Vector3d(0, 1, 0));
	//		for (size_t j = 0; j < key_lines.size() - 1; j++)
	//		{
	//			_render->AddEdge(key_lines[j][0], key_lines[j][1], Eigen::Vector3d(0, 1, 0));
	//			_render->AddEdge(key_lines[j][1], key_lines[j + 1][0], Eigen::Vector3d(0, 1, 0));
	//		}
	//		_render->AddEdge(key_lines.back()[0], key_lines.back()[1], Eigen::Vector3d(0, 1, 0));
	//		_render->AddEdge(key_lines.back()[1], *contact_polyline_[i].end_position_, Eigen::Vector3d(0, 1, 0));
	//	}
	//}

	// reorder the junction points for each part according to the part boundary loop
	// so that part_junction_points_[iPart][iPoint] and part_junction_points_[iPart][iPoint + 1] are connected by a contact_polyline (start to end or end to start)
	// we want the junction point order to be counterclockwise when looking from outside the part
	for (size_t iPart = 0; iPart < part_junction_points_.size(); iPart++)
	{
		if (part_junction_points_[iPart].size() <= 1)
		{
			continue;
		}
		vector<int> ordered_junction_indices;
		ordered_junction_indices.push_back(part_junction_points_[iPart][0]);
		// iteratively find the next junction point
		// until all junction points of this part are added
		while (ordered_junction_indices.size() < part_junction_points_[iPart].size())
		{
			bool made_progress = false;
			vector<int> two_ends{ ordered_junction_indices.front() };
			if (ordered_junction_indices.size() > 1)
			{
				two_ends.push_back(ordered_junction_indices.back()); // avoid duplicate at first point
			}

			for (int iEnd = 0; iEnd < two_ends.size();iEnd++)
			{
				int last_jp_index = two_ends[iEnd];
				for (size_t j = 0; j < junction_points_[last_jp_index].contact_polyline_indices_.size(); j++)
				{
					int cp_index = junction_points_[last_jp_index].contact_polyline_indices_[j];
					// check if this contact polyline contains the part
					if (all_contact_pairs_[cp_index][0] == iPart || all_contact_pairs_[cp_index][1] == iPart)
					{
						// find the other junction point of this contact polyline
						int next_jp_index = -1;
						if (contact_polyline_[cp_index].start_ == last_jp_index)
						{
							next_jp_index = contact_polyline_[cp_index].end_;
						}
						else if (contact_polyline_[cp_index].end_ == last_jp_index)
						{
							next_jp_index = contact_polyline_[cp_index].start_;
						}
						if (next_jp_index >= 0)
						{
							// check if next_jp_index is already in ordered_junction_indices
							bool already_in = false;
							for (size_t k = 0; k < ordered_junction_indices.size(); k++)
							{
								if (ordered_junction_indices[k] == next_jp_index)
								{
									already_in = true;
									break;
								}
							}
							if (!already_in)
							{
								if (iEnd == 0)
								{
									ordered_junction_indices.insert(ordered_junction_indices.begin(), next_jp_index);
								}
								else
								{
									ordered_junction_indices.push_back(next_jp_index);
								}
								made_progress = true;
								break;
							}
						}
					}
				}
			}
			if (!made_progress)
			{
				cout << "WARNING ContactModel::SetInitialModel: cannot extend chain further for part " << iPart << endl;
				break;
			}
		}

		part_junction_points_[iPart] = ordered_junction_indices;
		////add label of each junction point of part 1 to render
		//if (iPart == 1)
		//{
		//	for (size_t j = 0; j < part_junction_points_[iPart].size(); j++)
		//	{
		//		int jp_index = part_junction_points_[iPart][j];
		//		_render->AddText(junction_points_[jp_index].position_ + Eigen::Vector3d(0.01, 0,0), std::to_string(j));
		//	}
		//	//break;
		//}

		if (part_junction_points_[iPart].size() <= 1)
		{
			cout << "!!!!!!!!!!!!!!!!!!!ERROR!!!!!!!!!!! ContactModel::SetInitialModel: part " << iPart << " has less than 2 junction points !!!!!!!!!" << endl;
			continue;
		}
		else if (part_junction_points_[iPart].size() > 2) // for parts with exactly 2 junction points, it is tricky to decide the order, we skip that here
		{
			// we want the junction point order to be counterclockwise when looking from outside the part
			// we check first two junction points, and the contact polyline connecting them
			// the first junction point to second should be along the contact polyline direction (from start to end) iff this part is all_contact_pairs_[0]
			// the first junction point to second should be opposite to the contact polyline direction (from end to start) iff this part is all_contact_pairs_[1]
			// otherwise , we reverse the order
			int jp_index0 = part_junction_points_[iPart][0];
			int jp_index1 = part_junction_points_[iPart][1];
			// find the contact polyline connecting jp_index0 and jp_index1
			ContactPolyline* cp;
			bool found_cp = false;
			for (size_t k = 0; k < junction_points_[jp_index0].contact_polyline_indices_.size(); k++)
			{
				int cp_index = junction_points_[jp_index0].contact_polyline_indices_[k];
				if ((contact_polyline_[cp_index].start_ == jp_index0 && contact_polyline_[cp_index].end_ == jp_index1) ||
					(contact_polyline_[cp_index].end_ == jp_index0 && contact_polyline_[cp_index].start_ == jp_index1))
				{
					found_cp = true;
					cp = &contact_polyline_[cp_index];
					break;
				}
			}
			if (!found_cp)
			{
				cout << "WARNING!!!!!!!!!!! ContactModel::SetInitialModel: cannot find contact polyline connecting junction points " << jp_index0 << " and " << jp_index1 << " for part " << iPart << endl;
			}
			else
			{
				bool need_reverse = false;
				if (cp->start_ == jp_index0 && cp->key_contact_pair_[0] != iPart)
				{
					need_reverse = true;
				}
				else if (cp->end_ == jp_index0 && cp->key_contact_pair_[1] != iPart)
				{
					need_reverse = true;
				}
				if (need_reverse)
				{
					// reverse the order
					std::reverse(part_junction_points_[iPart].begin(), part_junction_points_[iPart].end());
				}
			}
		}
	}

	// is_part_closed_ == true iff the last junction point connects back to the first junction point in some contact polyline
	is_part_closed_.clear();
	is_part_closed_.resize(part_graph_->GetPartNum(), false);
	for (size_t iPart = 0; iPart < part_junction_points_.size(); iPart++)
	{
		if (part_junction_points_[iPart].size() <= 1)
		{
			continue;
		}
		int first_jp_index = part_junction_points_[iPart][0];
		int last_jp_index = part_junction_points_[iPart].back();
		// find the contact polyline connecting first_jp_index and last_jp_index
		for (size_t k = 0; k < junction_points_[first_jp_index].contact_polyline_indices_.size(); k++)
		{
			int cp_index = junction_points_[first_jp_index].contact_polyline_indices_[k];
			if ((contact_polyline_[cp_index].start_ == first_jp_index && contact_polyline_[cp_index].end_ == last_jp_index) ||
				(contact_polyline_[cp_index].end_ == first_jp_index && contact_polyline_[cp_index].start_ == last_jp_index))
			{
				is_part_closed_[iPart] = true;
				break;
			}
		}
	}

	// compute part_boundary_
	part_boundary_.clear();
	part_boundary_.resize(part_graph_->GetPartNum());

	for (size_t iPart = 0; iPart < part_junction_points_.size(); iPart++)
	{
		if (part_junction_points_[iPart].size() <= 1)
		{
			continue;
		}

		vector<bool> is_used(contact_polyline_.size(), false);

		for (size_t j = 0; j < part_junction_points_[iPart].size(); j++)
		{
			if (is_part_closed_[iPart] == false && j == part_junction_points_[iPart].size() - 1)
			{
				// open part, do not connect last junction point back to first junction point
				break;
			}
			int jp_index0 = part_junction_points_[iPart][j];
			int jp_index1 = part_junction_points_[iPart][(j + 1) % part_junction_points_[iPart].size()];
			// find the contact polyline connecting jp_index0 and jp_index1
			bool found_cp = false;
			for (size_t k = 0; k < junction_points_[jp_index0].contact_polyline_indices_.size(); k++)
			{
				int cp_index = junction_points_[jp_index0].contact_polyline_indices_[k];
				if ((contact_polyline_[cp_index].start_ == jp_index0 && contact_polyline_[cp_index].end_ == jp_index1)
					&& (all_contact_pairs_[cp_index][0] == iPart || all_contact_pairs_[cp_index][1] == iPart))
				{
					if (is_used[cp_index])
					{
						continue;
					}
					part_boundary_[iPart].push_back(std::make_pair(cp_index, true));
					found_cp = true;
					is_used[cp_index] = true;
					break;
				}
				else if ((contact_polyline_[cp_index].end_ == jp_index0 && contact_polyline_[cp_index].start_ == jp_index1)
					&& (all_contact_pairs_[cp_index][0] == iPart || all_contact_pairs_[cp_index][1] == iPart))
				{
					if (is_used[cp_index])
					{
						continue;
					}
					part_boundary_[iPart].push_back(std::make_pair(cp_index, false));
					found_cp = true;
					is_used[cp_index] = true;
					break;
				}
			}
			if (!found_cp)
			{
				cout << "!!!!!!!!!!!!!!!!!!!!!!!WARNING!!!!!!!!!!! ContactModel::SetInitialModel: cannot find contact polyline connecting junction points " << jp_index0 << " and " << jp_index1 << " for part " << iPart << endl;
			}
		}

		// special handling for parts with only two junction points
		if (part_junction_points_[iPart].size() == 2)
		{
			assert(part_junction_points_[iPart].size() == 2);
			cout << "ContactModel::SetInitialModel: part " << iPart << " has only two junction points, special handling!" << endl;
			for (int iPoly = 0; iPoly < 2; ++iPoly)
			{
				int cp_index = part_boundary_[iPart][iPoly].first;

				if (all_contact_pairs_[cp_index][0] == iPart)
				{
					part_boundary_[iPart][iPoly].second = true;
				}
				else
				{
					assert(all_contact_pairs_[cp_index][1] == iPart);
					part_boundary_[iPart][iPoly].second = false;
				}

			}
		}
	}

}

void ContactModel::UpdateJunctionPoint(int _junction_id, double _u, double _v, double _w)
{
	junction_points_[_junction_id].u_ = _u;
	junction_points_[_junction_id].v_ = _v;
	junction_points_[_junction_id].w_ = _w;
	junction_points_[_junction_id].UpdatePosition();
}

void ContactModel::UpdateKeyContactAngles(int _pair_id, int _contact_id, double _angle)
{
	contact_polyline_[_pair_id].key_contacts_[_contact_id].angle_ = _angle;
	contact_polyline_[_pair_id].key_contacts_[_contact_id].UpdateSquareInfos();
}

void ContactModel::UpdateKeyContact(int _pair_id, int _contact_id, 
	double _t, double _offset_up_down, double _l_forward, double _l_back, double _angle)
{
	const int& i = _pair_id;
	const int& iKey = _contact_id;

	contact_polyline_[i].key_contacts_[iKey].l_forward_ = _l_forward;
	contact_polyline_[i].key_contacts_[iKey].l_back_ = _l_back;
	contact_polyline_[i].key_contacts_[iKey].angle_ = _angle;

	UpdateKeyContactCenterNAxis_NotEvenUpdateItself(i, iKey, _t, _offset_up_down);

	contact_polyline_[_pair_id].key_contacts_[_contact_id].UpdateSquareInfos();
}

void ContactModel::UpdateContactPolylines_DefaultOffsetDirection()
{
	if (is_closed_ == false)
	{
		cout << "TODO TODO TODO TODO TODO TODO WARNING ContactModel::UpdateContactPolylines_DefaultOffsetDirection: for open model, set the supplementary offset directions towards normal direction!" << endl;
	}
	for (int i = 0; i < all_contact_pairs_.size(); i++)
	{
		// compute key_lines_
		contact_polyline_[i].ComputeKeyLines();

		// compute offset direction
		contact_polyline_[i].offset_directions_.resize(2 * contact_polyline_[i].num_key_ + 1);
		contact_polyline_[i].UpdateKeyOffsetDirection();
		if (is_closed_ == true)
		{
			if (contact_polyline_[i].num_key_ > 0)
			{
				// set the supplementary offset directions towards the plane center
				// first direction
				{
					Eigen::Vector3d dir = (plane_center_ - initial_contact_polyline_[i][0]).normalized();
					contact_polyline_[i].offset_directions_[0] = dir;
				}
				// last direction
				{
					Eigen::Vector3d dir = (plane_center_ - initial_contact_polyline_[i].back()).normalized();
					contact_polyline_[i].offset_directions_.back() = dir;
				}
				// middle directions
				for (int j = 0; j < contact_polyline_[i].num_key_ - 1; j++)
				{
					Eigen::Vector3d mid_point = 0.5 * (contact_polyline_[i].key_lines_[j][1] + contact_polyline_[i].key_lines_[j + 1][0]);
					Eigen::Vector3d dir = (plane_center_ - mid_point).normalized();
					int dir_index = 2 * j + 2;
					contact_polyline_[i].offset_directions_[dir_index] = dir;
				}
			}
			else if (contact_polyline_[i].num_key_ == 0)
			{
				Eigen::Vector3d mid = (initial_contact_polyline_[i][0] + initial_contact_polyline_[i].back())/2.0;
				contact_polyline_[i].offset_directions_[0] = (plane_center_ - mid).normalized();
				contact_polyline_[i].vertex_offset_directions_.resize(2);
				Eigen::Vector3d dir0 = (plane_center_ - initial_contact_polyline_[i][0]).normalized();
				contact_polyline_[i].vertex_offset_directions_[0] = dir0;
				Eigen::Vector3d dir1 = (plane_center_ - initial_contact_polyline_[i].back()).normalized();
				contact_polyline_[i].vertex_offset_directions_[1] = dir1;
			}
		}
		else
		{
			// for open model, 
			// set the supplementary offset directions towards normal direction
			// TODO change the naive implementation here
			if (contact_polyline_[i].num_key_ > 0)
			{
				// set the supplementary offset directions towards the plane center
				// first direction
				{
					Eigen::Vector3d dir = (plane_center_ - initial_contact_polyline_[i][0]).normalized();
					contact_polyline_[i].offset_directions_[0] = dir;
				}
				// last direction
				{
					Eigen::Vector3d dir = (plane_center_ - initial_contact_polyline_[i].back()).normalized();
					contact_polyline_[i].offset_directions_.back() = dir;
				}
				// middle directions
				for (int j = 0; j < contact_polyline_[i].num_key_ - 1; j++)
				{
					Eigen::Vector3d mid_point = 0.5 * (contact_polyline_[i].key_lines_[j][1] + contact_polyline_[i].key_lines_[j + 1][0]);
					Eigen::Vector3d dir = (plane_center_ - mid_point).normalized();
					int dir_index = 2 * j + 2;
					contact_polyline_[i].offset_directions_[dir_index] = dir;
				}
			}
			else if (contact_polyline_[i].num_key_ == 0)
			{
				Eigen::Vector3d mid = (initial_contact_polyline_[i][0] + initial_contact_polyline_[i].back()) / 2.0;
				contact_polyline_[i].offset_directions_[0] = (plane_center_ - mid).normalized();
				contact_polyline_[i].vertex_offset_directions_.resize(2);
				Eigen::Vector3d dir0 = (plane_center_ - initial_contact_polyline_[i][0]).normalized();
				contact_polyline_[i].vertex_offset_directions_[0] = dir0;
				Eigen::Vector3d dir1 = (plane_center_ - initial_contact_polyline_[i].back()).normalized();
				contact_polyline_[i].vertex_offset_directions_[1] = dir1;
			}
		}
		contact_polyline_[i].ComputePlaneInfos();
	}
}

void ContactModel::UpdateContactPolylines()
{
	for (int i = 0; i < all_contact_pairs_.size(); i++)
	{
		// compute key_lines_
		contact_polyline_[i].ComputeKeyLines();
		// compute offset direction
		//contact_polyline_[i].offset_directions_.resize(2 * contact_polyline_[i].num_key_ + 1);
		// print the offset directions
		for (size_t j = 0; j < contact_polyline_[i].offset_directions_.size(); j++)
		{
			cout << "ContactModel::UpdateContactPolylines: contact polyline " << i << " offset direction " << j << ": " << contact_polyline_[i].offset_directions_[j].transpose() << endl;
		}
		contact_polyline_[i].UpdateKeyOffsetDirection();
		contact_polyline_[i].ComputePlaneInfos();
	}
}

bool ContactModel::BuildPartMeshes(vector<OpenPolyMesh>& _part_meshes, RenderElements* _render, vector<OpenPolyMesh>* _swept_meshes, bool _log_info, double _thin_edge_threshold, double _construction_max_offset)
{
	if (is_closed_ == true)
	{
		BuildPartMeshes_Closed(base_surface_, _part_meshes, _render, _swept_meshes, _log_info, 0.0, _thin_edge_threshold, _construction_max_offset);
	}
	else
	{
		cout << "@@@@@@@@@@@@@@@@@@@@@@@@@WARNING@@@@@@@@@@@@@@@@@@@@@@@@@ContactModel::BuildPartMeshes: open model not implemented yet." << endl;
	}
	
	// previous code
	if (0)
	{
		Eigen::MatrixXd base_vertices;
		Eigen::MatrixXi base_faces;
		PolyMesh2Matrix(*base_surface_, base_vertices, base_faces);

		vector<SurfaceMesh> part_contacts;//_not_used
		vector<vector<Eigen::Vector3d>> polyline_chain_all;
		vector<vector<Eigen::Vector3d>> vertex_offset_direction_all;
		vector<vector<double>> upward_offsets_all;
		vector<vector<double>> downward_offsets_all;
		vector<vector<bool>> is_upward_collapsed_all;
		vector<vector<bool>> is_downward_collapsed_all;
		bool build_success = BuildPartContacts(part_contacts, polyline_chain_all, vertex_offset_direction_all,
			upward_offsets_all, downward_offsets_all, is_upward_collapsed_all, is_downward_collapsed_all, _render, _log_info);
		if (!build_success)
		{
			if (_log_info)
				cout << "ContactModel::BuildPartMeshes: failed to build contacts " << endl;
			return false;
		}

		if (_swept_meshes != nullptr)
		{
			_swept_meshes->clear();
			_swept_meshes->resize(part_graph_->GetPartNum());
		}
		_part_meshes.resize(part_graph_->GetPartNum());
		double large_radius = large_radius_;
		for (int iPart = 0; iPart < part_graph_->GetPartNum(); iPart++)
		{
			const vector<Eigen::Vector3d>& polyline_chain = polyline_chain_all[iPart];
			const vector<Eigen::Vector3d> vertex_offset_direction = vertex_offset_direction_all[iPart];
			const vector<double>& upward_offsets = upward_offsets_all[iPart];
			const vector<double>& downward_offsets = downward_offsets_all[iPart];
			const vector<bool>& is_upward_collapsed = is_upward_collapsed_all[iPart];
			const vector<bool>& is_downward_collapsed = is_downward_collapsed_all[iPart];

			size_t N = polyline_chain.size();// number of vertices
			// helpers for index wrap
			auto idx_prev = [&](int i)->int {
				if (i == 0) return is_part_closed_[iPart] ? (int)N - 1 : -1;
				return i - 1;
				};
			auto idx_next = [&](int i)->int {
				if (i == (int)N - 1) return is_part_closed_[iPart] ? 0 : -1;
				return i + 1;
				};

			// top polylines extend outward away from origin, then merge to a point
			// bottom polylines extend inward toward origin
			OpenPolyMesh swept_mesh_plus;

			// ========================================================================================================================
			// 1. contact faces
			// ========================================================================================================================

			// We'll store vertex indices per original vertex and per direction to avoid duplications
			vector<OpenPolyMesh::VertexHandle> up_vid(N);
			vector<OpenPolyMesh::VertexHandle> down_vid(N);
			vector<Eigen::Vector3d> p_up(N);
			vector<Eigen::Vector3d> p_down(N);
			for (int i = 0; i < (int)N; ++i) {
				Eigen::Vector3d dir = vertex_offset_direction[i];
				double dn = dir.norm();
				Eigen::Vector3d dirn = dir.normalized();

				p_up[i] = polyline_chain[i] - dirn * upward_offsets[i];
				p_down[i] = polyline_chain[i] + dirn * downward_offsets[i];

				if (!is_upward_collapsed[i])
				{
					up_vid[i] = swept_mesh_plus.add_vertex(OpenPolyMesh::Point(p_up[i][0], p_up[i][1], p_up[i][2]));
				}

				if (!is_downward_collapsed[i])
				{
					down_vid[i] = swept_mesh_plus.add_vertex(OpenPolyMesh::Point(p_down[i][0], p_down[i][1], p_down[i][2]));
				}
			}
			// set the collapsed up_vid,down_vid to the next valid vertex to avoid invalid indices
			for (int i = 0; i < (int)N; ++i) {
				if (is_upward_collapsed[i]) {
					// find next valid up_vid
					int j = idx_next(i);
					while (j != -1 && is_upward_collapsed[j]) {
						j = idx_next(j);
					}
					if (j != -1) {
						up_vid[i] = up_vid[j];
					}
				}
				if (is_downward_collapsed[i]) {
					// find next valid down_vid
					int j = idx_next(i);
					while (j != -1 && is_downward_collapsed[j]) {
						j = idx_next(j);
					}
					if (j != -1) {
						down_vid[i] = down_vid[j];
					}
				}
			}

			// Create triangles for each edge, both directions
			for (int i = 0; i < (int)N; ++i) {
				int j = idx_next(i);
				if (j == -1) continue;

				// quad: (di, dj, up_j, up_i) -> two triangles (di, dj, up_j) and (di, up_j, up_i)
				auto di = down_vid[i];
				auto dj = down_vid[j];
				auto ui = up_vid[i];
				auto uj = up_vid[j];
				if (di != dj)
				{
					swept_mesh_plus.add_face(di, dj, uj);
				}

				if (ui != uj)
				{
					swept_mesh_plus.add_face(di, uj, ui);
				}
			}

			// ========================================================================================================================
			// 2. extending outward to a large radius and merging to a point
			// ========================================================================================================================

			// the upward extended points
			vector<OpenPolyMesh::VertexHandle> extended_up_vid(N);
			for (int i = 0; i < (int)N; ++i) {
				if (!is_upward_collapsed[i]) {
					Eigen::Vector3d dir = (p_up[i] - plane_center_).normalized();
					Eigen::Vector3d p_ext_up = p_up[i] + dir * large_radius;// the line is along the direction from plane center to p_up[i]
					extended_up_vid[i] = swept_mesh_plus.add_vertex(OpenPolyMesh::Point(p_ext_up[0], p_ext_up[1], p_ext_up[2]));
				}
			}
			// set the collapsed extended_up_vid to the next valid vertex to avoid invalid indices
			for (int i = 0; i < (int)N; ++i) {
				if (is_upward_collapsed[i]) {
					// find next valid extended_up_vid
					int j = idx_next(i);
					while (j != -1 && is_upward_collapsed[j]) {
						j = idx_next(j);
					}
					if (j != -1) {
						extended_up_vid[i] = extended_up_vid[j];
					}
				}
			}

			// Create triangles for each upward polyline edge
			for (int i = 0; i < (int)N; ++i) {
				int j = idx_next(i);
				if (j == -1) continue;
				// quad: (up_i, up_j, ext_up_j, ext_up_i) -> two triangles (up_i, up_j, ext_up_j) and (up_i, ext_up_j, ext_up_i)
				auto ui = up_vid[i];
				auto uj = up_vid[j];
				auto eui = extended_up_vid[i];
				auto euj = extended_up_vid[j];
				if (ui != uj)
				{
					swept_mesh_plus.add_face(ui, uj, euj);
				}
				if (eui != euj)
				{
					swept_mesh_plus.add_face(ui, euj, eui);
				}
			}

			// the merged point
			const Eigen::Vector3d part_velocity = (*part_graph_->GetPartVelocityPointer())[iPart].normalized();
			const Eigen::Vector3d merged_point = part_velocity * 1.5 * large_radius; // the merged point is along the part velocity direction
			OpenPolyMesh::VertexHandle merged_vid = swept_mesh_plus.add_vertex(OpenPolyMesh::Point(merged_point[0], merged_point[1], merged_point[2]));

			// create triangles connecting extended_up_vid to merged_vid
			for (int i = 0; i < (int)N; ++i) {
				int j = idx_next(i);
				if (j == -1) continue;
				// triangle: (ext_up_i, ext_up_j, merged)
				auto eui = extended_up_vid[i];
				auto euj = extended_up_vid[j];
				if (eui != euj)
				{
					swept_mesh_plus.add_face(eui, euj, merged_vid);
				}
			}

			// ========================================================================================================================
			// 3. extending inward to a small sphere: center as plane center, radius = small_radius
			// different from upward extension, it's like merging to different points on the small sphere
			// ========================================================================================================================
			// create triangles connecting down_vid to the merged point on the small sphere
			const Eigen::Vector3d inward_merged_point = part_velocity * small_radius_ + plane_center_; // the merged point is along the part velocity direction
			OpenPolyMesh::VertexHandle inward_merged_vid = swept_mesh_plus.add_vertex(OpenPolyMesh::Point(inward_merged_point[0], inward_merged_point[1], inward_merged_point[2]));
			for (int i = 0; i < (int)N; ++i) {
				int j = idx_next(i);
				if (j == -1) continue;
				// notice that triangle has one edge (down_j, down_i) reversed order to ensure correct normal direction
				// triangle: (down_j, down_i, center)
				auto di = down_vid[i];
				auto dj = down_vid[j];
				if (di != dj)
				{
					swept_mesh_plus.add_face(dj, di, inward_merged_vid);
				}
			}

			if (_swept_meshes != nullptr)
				_swept_meshes->at(iPart) = swept_mesh_plus;

			// intersect with base surface to get final part mesh
			meshhelp::MeshBoolean mesh_boolean;
			Eigen::MatrixXd swept_mesh_plus_vertices;
			Eigen::MatrixXi swept_mesh_plus_faces;
			Eigen::MatrixXd part_vertices;
			Eigen::MatrixXi part_faces;
			PolyMesh2Matrix(swept_mesh_plus, swept_mesh_plus_vertices, swept_mesh_plus_faces);
			mesh_boolean.MeshIntersect(base_vertices, base_faces,
				swept_mesh_plus_vertices, swept_mesh_plus_faces, /*out*/ part_vertices, part_faces);
			Matrix2PolyMesh(_part_meshes[iPart], part_vertices, part_faces);
		}
	}

	return true;
}

bool ContactModel::BuildPartMeshes_Closed(const OpenPolyMesh* _global_shape, vector<OpenPolyMesh>& _part_meshes, 
	RenderElements* _render, vector<OpenPolyMesh>* _swept_meshes, bool _log_info, double _crop_center_sphere, double _thin_edge_threshold, double _construction_max_offset,
	const vector<Eigen::MatrixXd>* _center_decomposed_vertices, const vector<Eigen::MatrixXi>* _center_decomposed_faces, bool _union_center_decomposed,
	std::vector<std::array<OpenMesh::Vec3f, 4>>* _quads, vector<vector<std::array<OpenMesh::Vec3f, 4>>>* _part_contacts)
{
	// parameters
	double thin_edge_threshold = _thin_edge_threshold;
	bool output_swept_mesh_is_full = false;

	// =========================================================================================================
	// 1. build contacts, mainly to find how long can each vertex extend upward and downward
	// =========================================================================================================

	vector<SurfaceMesh> part_contacts;//_not_used
	vector<vector<Eigen::Vector3d>> polyline_chain_all;
	vector<vector<Eigen::Vector3d>> vertex_offset_direction_all;
	vector<vector<double>> upward_offsets_all;
	vector<vector<double>> downward_offsets_all;
	vector<vector<bool>> is_upward_collapsed_all;
	vector<vector<bool>> is_downward_collapsed_all;
	bool build_success = BuildPartContacts(part_contacts, polyline_chain_all, vertex_offset_direction_all,
		upward_offsets_all, downward_offsets_all, is_upward_collapsed_all, is_downward_collapsed_all, _render, _log_info, _construction_max_offset,_thin_edge_threshold);
	if (!build_success)
	{
		if (_log_info)
			cout << "ContactModel::BuildPartMeshes_Closed: failed to build contacts " << endl;
		return false;
	}

	// =========================================================================================================
	// 2. for each part, build the swept mesh that connects contact polyline to outer merged point and inner merged point
	// =========================================================================================================

	double large_radius = large_radius_;
	double max_distance_to_center = 0.0;// each p_down distance to plane_center_, find the maximum one of all parts
	vector<OpenPolyMesh> swept_mesh_plus_all(part_graph_->GetPartNum());// this is a volume that connects the part contact polyline to the outer merged point and inner merged point
	vector<vector<OpenPolyMesh>> thin_piece_to_remove_all(part_graph_->GetPartNum());// for each part, store the thin pieces to remove later
	if (_part_contacts != nullptr)
	{
		_part_contacts->clear();
		_part_contacts->resize(part_graph_->GetPartNum());
	}
	int part_start = 0;
	for (int iPart = part_start; iPart < part_graph_->GetPartNum(); iPart++)
	{
		const vector<Eigen::Vector3d>& polyline_chain = polyline_chain_all[iPart];
		const vector<Eigen::Vector3d> vertex_offset_direction = vertex_offset_direction_all[iPart];
		const vector<double>& upward_offsets = upward_offsets_all[iPart];
		const vector<double>& downward_offsets = downward_offsets_all[iPart];
		const vector<bool>& is_upward_collapsed = is_upward_collapsed_all[iPart];
		const vector<bool>& is_downward_collapsed = is_downward_collapsed_all[iPart];

		size_t N = polyline_chain.size();// number of vertices
		// helpers for index wrap
		auto idx_prev = [&](int i)->int {
			if (i == 0) return is_part_closed_[iPart] ? (int)N - 1 : -1;
			return i - 1;
			};
		auto idx_next = [&](int i)->int {
			if (i == (int)N - 1) return is_part_closed_[iPart] ? 0 : -1;
			return i + 1;
			};

		// top polylines extend outward away from origin, then merge to a point
		// bottom polylines extend inward toward origin
		OpenPolyMesh swept_mesh_plus;

		// ========================================================================================================================
		// 1. contact faces
		// ========================================================================================================================

		// We'll store vertex indices per original vertex and per direction to avoid duplications
		vector<OpenPolyMesh::VertexHandle> up_vid(N);
		vector<OpenPolyMesh::VertexHandle> down_vid(N);
		vector<Eigen::Vector3d> p_up(N);
		vector<Eigen::Vector3d> p_down(N);
		for (int i = 0; i < (int)N; ++i) {
			Eigen::Vector3d dir = vertex_offset_direction[i];
			double dn = dir.norm();
			Eigen::Vector3d dirn = dir.normalized();

			p_up[i] = polyline_chain[i] - dirn * upward_offsets[i];
			p_down[i] = polyline_chain[i] + dirn * downward_offsets[i];

			if (!is_upward_collapsed[i])
			{
				up_vid[i] = swept_mesh_plus.add_vertex(OpenPolyMesh::Point(p_up[i][0], p_up[i][1], p_up[i][2]));
			}

			if (!is_downward_collapsed[i])
			{
				down_vid[i] = swept_mesh_plus.add_vertex(OpenPolyMesh::Point(p_down[i][0], p_down[i][1], p_down[i][2]));
			}
		}
		// set the collapsed up_vid,down_vid to the next valid vertex to avoid invalid indices
		for (int i = 0; i < (int)N; ++i) {
			if (is_upward_collapsed[i]) {
				// find next valid up_vid
				int j = idx_next(i);
				while (j != -1 && is_upward_collapsed[j]) {
					j = idx_next(j);
				}
				if (j != -1) {
					up_vid[i] = up_vid[j];
				}
			}
			if (is_downward_collapsed[i]) {
				// find next valid down_vid
				int j = idx_next(i);
				while (j != -1 && is_downward_collapsed[j]) {
					j = idx_next(j);
				}
				if (j != -1) {
					down_vid[i] = down_vid[j];
				}
			}
		}

		// Create triangles for each edge, both directions
		for (int i = 0; i < (int)N; ++i) {
			int j = idx_next(i);
			if (j == -1) continue;

			// quad: (di, dj, up_j, up_i) -> two triangles (di, dj, up_j) and (di, up_j, up_i)
			auto di = down_vid[i];
			auto dj = down_vid[j];
			auto ui = up_vid[i];
			auto uj = up_vid[j];
			if (di != dj)
			{
				swept_mesh_plus.add_face(di, dj, uj);
			}

			if (ui != uj)
			{
				swept_mesh_plus.add_face(di, uj, ui);
			}

			if (_quads != nullptr)
			{
				// add to _quads if not existing
				// check existence
				bool quad_exists = false;
				for (int q = 0; q < _quads->size(); ++q)
				{
					auto& quad = _quads->at(q);
					if ((quad[0] == OpenMesh::Vec3f(swept_mesh_plus.point(di)[0], swept_mesh_plus.point(di)[1], swept_mesh_plus.point(di)[2]) &&
						quad[1] == OpenMesh::Vec3f(swept_mesh_plus.point(dj)[0], swept_mesh_plus.point(dj)[1], swept_mesh_plus.point(dj)[2]) &&
						quad[2] == OpenMesh::Vec3f(swept_mesh_plus.point(uj)[0], swept_mesh_plus.point(uj)[1], swept_mesh_plus.point(uj)[2]) &&
						quad[3] == OpenMesh::Vec3f(swept_mesh_plus.point(ui)[0], swept_mesh_plus.point(ui)[1], swept_mesh_plus.point(ui)[2])))
					{
						quad_exists = true;
					}
				}

				if (!quad_exists)
				{
					_quads->push_back({ OpenMesh::Vec3f(swept_mesh_plus.point(di)[0], swept_mesh_plus.point(di)[1], swept_mesh_plus.point(di)[2]),
										OpenMesh::Vec3f(swept_mesh_plus.point(dj)[0], swept_mesh_plus.point(dj)[1], swept_mesh_plus.point(dj)[2]),
										OpenMesh::Vec3f(swept_mesh_plus.point(uj)[0], swept_mesh_plus.point(uj)[1], swept_mesh_plus.point(uj)[2]),
										OpenMesh::Vec3f(swept_mesh_plus.point(ui)[0], swept_mesh_plus.point(ui)[1], swept_mesh_plus.point(ui)[2]) });
				}
				
			}
			else
			{
				//cout << "_quads is nullptr, not adding quad." << endl;
			}

			if (_part_contacts != nullptr)
			{
				_part_contacts->at(iPart).push_back({ OpenMesh::Vec3f(swept_mesh_plus.point(di)[0], swept_mesh_plus.point(di)[1], swept_mesh_plus.point(di)[2]),
									OpenMesh::Vec3f(swept_mesh_plus.point(dj)[0], swept_mesh_plus.point(dj)[1], swept_mesh_plus.point(dj)[2]),
									OpenMesh::Vec3f(swept_mesh_plus.point(uj)[0], swept_mesh_plus.point(uj)[1], swept_mesh_plus.point(uj)[2]),
									OpenMesh::Vec3f(swept_mesh_plus.point(ui)[0], swept_mesh_plus.point(ui)[1], swept_mesh_plus.point(ui)[2]) });	
			}

		}

		// compute max_distance_to_center
		for (int i = 0; i < (int)N; ++i) {
			if (!is_downward_collapsed[i]) {
				double dist = (p_down[i] - plane_center_).norm();
				if (dist > max_distance_to_center) {
					max_distance_to_center = dist;
				}
			}
		}

		if (_swept_meshes != nullptr && !output_swept_mesh_is_full)
		{
			_swept_meshes->push_back(swept_mesh_plus);
			//// add all thin pieces to _swept_meshes for visualization
			//for (int iThin = 0; iThin < (int)thin_piece_to_remove_all[iPart].size(); iThin++)
			//{
			//	_swept_meshes->push_back(thin_piece_to_remove_all[iPart][iThin]);
			//}

		}

		// ========================================================================================================================
		// 2. extending outward to a large radius and merging to a point
		// ========================================================================================================================
		const Eigen::Vector3d part_velocity = (*part_graph_->GetPartVelocityPointer())[iPart].normalized();

		if (1)
		{
			// the upward extended points
			vector<OpenPolyMesh::VertexHandle> extended_up_vid(N);
			for (int i = 0; i < (int)N; ++i) {
				if (!is_upward_collapsed[i]) {
					Eigen::Vector3d dir = (p_up[i] - plane_center_).normalized();
					Eigen::Vector3d p_ext_up = p_up[i] + dir * large_radius;// the line is along the direction from plane center to p_up[i]
					extended_up_vid[i] = swept_mesh_plus.add_vertex(OpenPolyMesh::Point(p_ext_up[0], p_ext_up[1], p_ext_up[2]));
				}
			}
			// set the collapsed extended_up_vid to the next valid vertex to avoid invalid indices
			for (int i = 0; i < (int)N; ++i) {
				if (is_upward_collapsed[i]) {
					// find next valid extended_up_vid
					int j = idx_next(i);
					while (j != -1 && is_upward_collapsed[j]) {
						j = idx_next(j);
					}
					if (j != -1) {
						extended_up_vid[i] = extended_up_vid[j];
					}
				}
			}

			// the merged point
			const Eigen::Vector3d merged_point = part_velocity * 1.5 * large_radius; // the merged point is along the part velocity direction
			OpenPolyMesh::VertexHandle merged_vid = swept_mesh_plus.add_vertex(OpenPolyMesh::Point(merged_point[0], merged_point[1], merged_point[2]));

			// a new method to avoid thin pieces (same with the downward approach in the next block of code)
			// we check whether an edge is too short, if so, we may avoid connecting it to the inward merged point directly, but rather, create a cap directly near the edge
			// by default, all edges are possibly to be processed(processed means edge is too short and we will create a cap)
			// when an edge is processed, we will set the 2-ring neighboring edges to be not processed to avoid geometry issue
			// when an edge is processed, we will also set the 1-ring neighboring edges to be not normal processed to avoid geometry issue
			vector<bool> edge_to_process((int)N, true);
			vector<bool> normal_process((int)N, true);
			for (int i = 0; i < (int)N; ++i) {
				int j = idx_next(i);
				if (j == -1) continue;
				auto ui = up_vid[i];
				auto uj = up_vid[j];
				int j_next = idx_next(j);
				int i_prev = idx_prev(i);

				// check whether to process this edge for thin piece construction
				// if found out this edge is not suitable, set edge_to_process[i] = false, and construct the triangle normally later
				if (edge_to_process[i])
				{
					// check whether this edge is to be processed
					double edge_length = (p_up[i] - p_up[j]).norm();
					if (ui != uj && edge_length < thin_edge_threshold)
					{
						if (j_next == -1 || i_prev == -1)
						{
							edge_to_process[i] = false;
						}
						else
						{
							// p_up[i_prev] distance to side line (j,j_next)
							// p_up[j_next] distance to side line (i_prev,i)
							// if one distance is smaller than a threshold, we consider this edge is suitable for thin piece construction
							// this is to check the back side of the thin piece, we have to ensure it is thin as well
							double distance_i_prev_to_side = DistancePointToLineSegment(p_up[i_prev], p_up[j], p_up[j_next]);
							double distance_j_next_to_side = DistancePointToLineSegment(p_up[j_next], p_up[i_prev], p_up[i]);
							// add more more condition to determine whether to process thin piece
							// check whether the side lines are parallel
							// this is to check whether the thin edge is the middle edge connecting two key lines
							Eigen::Vector3d side_dir1 = (p_up[j_next] - p_up[j]).normalized();
							Eigen::Vector3d side_dir2 = (p_up[i] - p_up[i_prev]).normalized();
							double side_dir_dot = abs(side_dir1.dot(side_dir2));// the closer to 1.0, the more parallel they are, only process it when they are parallel enough
							if (min(distance_i_prev_to_side, distance_j_next_to_side) > thin_edge_threshold ||
								side_dir_dot < 1.0 - 1e-2)
							{
								// this edge is not suitable for constructing thin piece, skip it
								edge_to_process[i] = false;

							}
							else
							{
								edge_to_process[i] = true;
								normal_process[i] = false;
								// set the 2-ring neighboring edges to be not processed
								// 1-ring neighbors
								if (j != -1)
								{
									normal_process[j] = false;
									edge_to_process[j] = false;
								}
								if (i_prev != -1)
								{
									normal_process[i_prev] = false;
									edge_to_process[i_prev] = false;
								}
								// 2-ring neighbors
								if (j_next != -1)
								{
									edge_to_process[j_next] = false;
								}
								int i_prev2 = idx_prev(i_prev);
								if (i_prev2 != -1)
								{
									edge_to_process[i_prev2] = false;
								}
							}
						}
					}
					else
					{
						edge_to_process[i] = false;
					}
				}
			}

			// Create triangles for each upward polyline edge
			//vector<int> extended_up_vid_deleted_indices;// store the deleted extended_up_vid indices for later use
			for (int i = 0; i < (int)N; ++i) {
				int j = idx_next(i);
				if (j == -1) continue;
				// quad: (up_i, up_j, ext_up_j, ext_up_i) -> two triangles (up_i, up_j, ext_up_j) and (up_i, ext_up_j, ext_up_i)
				auto ui = up_vid[i];
				auto uj = up_vid[j];
				auto eui = extended_up_vid[i];
				auto euj = extended_up_vid[j];

				// if this edge is not specially processed, construct the triangle normally
				if (edge_to_process[i] == false && normal_process[i] == true)
				{
					// construct it the normal way
					if (ui != uj)
					{
						swept_mesh_plus.add_face(ui, uj, euj);
					}
					if (eui != euj)
					{
						swept_mesh_plus.add_face(ui, euj, eui);

						swept_mesh_plus.add_face(eui, euj, merged_vid);

					}

					if (_quads != nullptr)
					{
						// add to _quads if not existing
						// check existence
						bool quad_exists = false;
						for (int q = 0; q < _quads->size(); ++q)
						{
							auto& quad = _quads->at(q);
							if ((quad[0] == OpenMesh::Vec3f(swept_mesh_plus.point(ui)[0], swept_mesh_plus.point(ui)[1], swept_mesh_plus.point(ui)[2]) &&
								quad[1] == OpenMesh::Vec3f(swept_mesh_plus.point(uj)[0], swept_mesh_plus.point(uj)[1], swept_mesh_plus.point(uj)[2]) &&
								quad[2] == OpenMesh::Vec3f(swept_mesh_plus.point(euj)[0], swept_mesh_plus.point(euj)[1], swept_mesh_plus.point(euj)[2]) &&
								quad[3] == OpenMesh::Vec3f(swept_mesh_plus.point(eui)[0], swept_mesh_plus.point(eui)[1], swept_mesh_plus.point(eui)[2])))
							{
								quad_exists = true;
							}
						}

						if (!quad_exists)
						{
							_quads->push_back({ OpenMesh::Vec3f(swept_mesh_plus.point(ui)[0], swept_mesh_plus.point(ui)[1], swept_mesh_plus.point(ui)[2]),
												OpenMesh::Vec3f(swept_mesh_plus.point(uj)[0], swept_mesh_plus.point(uj)[1], swept_mesh_plus.point(uj)[2]),
												OpenMesh::Vec3f(swept_mesh_plus.point(euj)[0], swept_mesh_plus.point(euj)[1], swept_mesh_plus.point(euj)[2]),
												OpenMesh::Vec3f(swept_mesh_plus.point(eui)[0], swept_mesh_plus.point(eui)[1], swept_mesh_plus.point(eui)[2]) });
						}

					}

				}
				else if (edge_to_process[i] == true && normal_process[i] == false)
				{
					int j_next = idx_next(j);
					int i_prev = idx_prev(i);
					if (j_next == -1 || i_prev == -1)
					{
						cout << "@@@@@@@@@@@@@@@@@@@@@@@@@ERROR@@@@@@@@@@@@@@@@@@@@@@@@@ContactModel::BuildPartMeshes_Closed: logic error in upward thin piece construction." << endl;
						continue;
					}
					// add a quad face: (p_up[i_prev], p_up[i], p_up[j], p_up[j_next])
					vector<OpenPolyMesh::VertexHandle> quad_base_vids;
					quad_base_vids.push_back(up_vid[i_prev]);
					quad_base_vids.push_back(up_vid[i]);
					quad_base_vids.push_back(up_vid[j]);
					quad_base_vids.push_back(up_vid[j_next]);
					swept_mesh_plus.add_face(quad_base_vids);
					//cout << "3333333333333333333333333333333" << endl;

					// add a quad face (i_prev, j_next, ext_up_j_next, ext_up_i_prev)
					swept_mesh_plus.add_face(up_vid[i_prev], up_vid[j_next], extended_up_vid[j_next], extended_up_vid[i_prev]);
					//cout << "44444444444444444444444444444444" << endl;

					// add merged triangles for the quad face
					swept_mesh_plus.add_face(extended_up_vid[i_prev], extended_up_vid[j_next], merged_vid);
					//cout << "55555555555555555555555555555555" << endl;

					//// delete the vertex ext_up_i and ext_up_j, and do not use them
					////extended_up_vid_deleted_indices.push_back(i);
					////extended_up_vid_deleted_indices.push_back(j);
					//auto vh = swept_mesh_plus.vertex_handle(eui.idx());

					//// Check if the vertex handle is valid
					//if (swept_mesh_plus.is_valid_handle(vh)) {
					//	bool has_faces = false;

					//	for (auto vf_it = swept_mesh_plus.vf_iter(vh); vf_it.is_valid(); ++vf_it) {
					//		has_faces = true;
					//		std::cout << "Vertex is connected to face with handle: "
					//			<< vf_it->idx() << std::endl;
					//	}

					//	if (!has_faces) {
					//		std::cout << "Vertex has no incident faces." << std::endl;
					//	}
					//}
					//vh = swept_mesh_plus.vertex_handle(euj.idx());
					//// Check if the vertex handle is valid
					//if (swept_mesh_plus.is_valid_handle(vh)) {
					//	bool has_faces = false;

					//	for (auto vf_it = swept_mesh_plus.vf_iter(vh); vf_it.is_valid(); ++vf_it) {
					//		has_faces = true;
					//		std::cout << "Vertex is connected to face with handle: "
					//			<< vf_it->idx() << std::endl;
					//	}

					//	if (!has_faces) {
					//		std::cout << "Vertex has no incident faces." << std::endl;
					//	}
					//}

					//if (swept_mesh_plus.is_valid_handle(swept_mesh_plus.vertex_handle(eui.idx()))) {
					//
					//swept_mesh_plus.delete_vertex(swept_mesh_plus.vertex_handle(eui.idx()), true);
					//}

					//if (swept_mesh_plus.is_valid_handle(swept_mesh_plus.vertex_handle(euj.idx()))) {

					//	swept_mesh_plus.delete_vertex(swept_mesh_plus.vertex_handle(euj.idx()), true);
					//}

					//cout << "666666666666666666666666666666666" << endl;

				}
				else if (edge_to_process[i] == true && normal_process[i] == true)
				{
					cout << "@@@@@@@@@@@@@@@@@@@@@@@@@ERROR@@@@@@@@@@@@@@@@@@@@@@@@@ContactModel::BuildPartMeshes_Closed: logic error in upward thin piece construction." << endl;
				}

			}

			swept_mesh_plus.garbage_collection();
		}
		else
		{
			// the upward extended points
			vector<OpenPolyMesh::VertexHandle> extended_up_vid(N);
			for (int i = 0; i < (int)N; ++i) {
				if (!is_upward_collapsed[i]) {
					Eigen::Vector3d dir = (p_up[i] - plane_center_).normalized();
					Eigen::Vector3d p_ext_up = p_up[i] + dir * large_radius;// the line is along the direction from plane center to p_up[i]
					extended_up_vid[i] = swept_mesh_plus.add_vertex(OpenPolyMesh::Point(p_ext_up[0], p_ext_up[1], p_ext_up[2]));
				}
			}
			// set the collapsed extended_up_vid to the next valid vertex to avoid invalid indices
			for (int i = 0; i < (int)N; ++i) {
				if (is_upward_collapsed[i]) {
					// find next valid extended_up_vid
					int j = idx_next(i);
					while (j != -1 && is_upward_collapsed[j]) {
						j = idx_next(j);
					}
					if (j != -1) {
						extended_up_vid[i] = extended_up_vid[j];
					}
				}
			}

			// Create triangles for each upward polyline edge
			for (int i = 0; i < (int)N; ++i) {
				int j = idx_next(i);
				if (j == -1) continue;
				// quad: (up_i, up_j, ext_up_j, ext_up_i) -> two triangles (up_i, up_j, ext_up_j) and (up_i, ext_up_j, ext_up_i)
				auto ui = up_vid[i];
				auto uj = up_vid[j];
				auto eui = extended_up_vid[i];
				auto euj = extended_up_vid[j];
				if (ui != uj)
				{
					swept_mesh_plus.add_face(ui, uj, euj);
				}
				if (eui != euj)
				{
					swept_mesh_plus.add_face(ui, euj, eui);
				}

				if (_quads != nullptr)
				{
					// add to _quads if not existing
					// check existence
					bool quad_exists = false;
					for (int q = 0; q < _quads->size(); ++q)
					{
						auto& quad = _quads->at(q);
						if ((quad[0] == OpenMesh::Vec3f(swept_mesh_plus.point(ui)[0], swept_mesh_plus.point(ui)[1], swept_mesh_plus.point(ui)[2]) &&
							quad[1] == OpenMesh::Vec3f(swept_mesh_plus.point(uj)[0], swept_mesh_plus.point(uj)[1], swept_mesh_plus.point(uj)[2]) &&
							quad[2] == OpenMesh::Vec3f(swept_mesh_plus.point(euj)[0], swept_mesh_plus.point(euj)[1], swept_mesh_plus.point(euj)[2]) &&
							quad[3] == OpenMesh::Vec3f(swept_mesh_plus.point(eui)[0], swept_mesh_plus.point(eui)[1], swept_mesh_plus.point(eui)[2])))
						{
							quad_exists = true;
						}
					}

					if (!quad_exists)
					{
						_quads->push_back({ OpenMesh::Vec3f(swept_mesh_plus.point(ui)[0], swept_mesh_plus.point(ui)[1], swept_mesh_plus.point(ui)[2]),
											OpenMesh::Vec3f(swept_mesh_plus.point(uj)[0], swept_mesh_plus.point(uj)[1], swept_mesh_plus.point(uj)[2]),
											OpenMesh::Vec3f(swept_mesh_plus.point(euj)[0], swept_mesh_plus.point(euj)[1], swept_mesh_plus.point(euj)[2]),
											OpenMesh::Vec3f(swept_mesh_plus.point(eui)[0], swept_mesh_plus.point(eui)[1], swept_mesh_plus.point(eui)[2]) });
					}

				}
			}

			// the merged point
			const Eigen::Vector3d merged_point = part_velocity * 1.5 * large_radius; // the merged point is along the part velocity direction
			OpenPolyMesh::VertexHandle merged_vid = swept_mesh_plus.add_vertex(OpenPolyMesh::Point(merged_point[0], merged_point[1], merged_point[2]));

			// create triangles connecting extended_up_vid to merged_vid
			for (int i = 0; i < (int)N; ++i) {
				int j = idx_next(i);
				if (j == -1) continue;
				// triangle: (ext_up_i, ext_up_j, merged)
				auto eui = extended_up_vid[i];
				auto euj = extended_up_vid[j];
				if (eui != euj)
				{
					swept_mesh_plus.add_face(eui, euj, merged_vid);
				}
			}
		}


		// ========================================================================================================================
		// 3. extending inward to a small sphere: center as plane center, radius = small_radius
		// different from upward extension, it's like merging to different points on the small sphere
		// ========================================================================================================================
		// create triangles connecting down_vid to the merged point on the small sphere
		const Eigen::Vector3d inward_merged_point = part_velocity * small_radius_ + plane_center_; // the merged point is along the part velocity direction
		OpenPolyMesh::VertexHandle inward_merged_vid = swept_mesh_plus.add_vertex(OpenPolyMesh::Point(inward_merged_point[0], inward_merged_point[1], inward_merged_point[2]));
		//for (int i = 0; i < (int)N; ++i) {
		//	int j = idx_next(i);
		//	if (j == -1) continue;
		//	// notice that triangle has one edge (down_j, down_i) reversed order to ensure correct normal direction
		//	// triangle: (down_j, down_i, center)
		//	auto di = down_vid[i];
		//	auto dj = down_vid[j];
		//	if (di != dj)
		//	{
		//		swept_mesh_plus.add_face(dj, di, inward_merged_vid);
		//	}
		//}
		// a new method to avoid thin pieces
		// we check whether an edge is too short, if so, we may avoid connecting it to the inward merged point directly, but rather, create a cap directly near the edge
		// by default, all edges are possibly to be processed(processed means edge is too short and we will create a cap)
		// when an edge is processed, we will set the 2-ring neighboring edges to be not processed to avoid geometry issue
		// when an edge is processed, we will also set the 1-ring neighboring edges to be not normal processed to avoid geometry issue
		vector<bool> edge_to_process((int)N, true);
		vector<bool> normal_process((int)N, true);
		for (int i = 0; i < (int)N; ++i) {
			int j = idx_next(i);
			if (j == -1) continue;
			auto di = down_vid[i];
			auto dj = down_vid[j];
			int j_next = idx_next(j);
			int i_prev = idx_prev(i);

			// check whether to process this edge for thin piece construction
			// if found out this edge is not suitable, set edge_to_process[i] = false, and construct the triangle normally later
			if (edge_to_process[i])
			{
				// check whether this edge is to be processed
				double edge_length = (p_down[i] - p_down[j]).norm();
				if (di != dj && edge_length < thin_edge_threshold)
				{
					if (j_next == -1 || i_prev == -1)
					{
						edge_to_process[i] = false;
					}
					else
					{
						{// this was previous method of deciding whether to process thin piece
						//double edge_length2 = (p_down[i_prev] - p_down[j_next]).norm();
						//double side_edge_length1 = (p_down[i_prev] - p_down[i]).norm();
						//double side_edge_length2 = (p_down[j_next] - p_down[j]).norm();
						//if (edge_length2 > min(side_edge_length1, side_edge_length2))
						//{
						//	// this edge is not suitable for constructing thin piece, skip it
						//	edge_to_process[i] = false;

						//}
						}
						// p_down[i_prev] distance to side line (j,j_next)
						// p_down[j_next] distance to side line (i_prev,i)
						// if one distance is smaller than a threshold, we consider this edge is suitable for thin piece construction
						// this is to check the back side of the thin piece, we have to ensure it is thin as well
						double distance_i_prev_to_side = DistancePointToLineSegment(p_down[i_prev], p_down[j], p_down[j_next]);
						double distance_j_next_to_side = DistancePointToLineSegment(p_down[j_next], p_down[i_prev], p_down[i]);
						// add more more condition to determine whether to process thin piece
						// check whether the side lines are parallel
						// this is to check whether the thin edge is the middle edge connecting two key lines
						Eigen::Vector3d side_dir1 = (p_down[j_next] - p_down[j]).normalized();
						Eigen::Vector3d side_dir2 = (p_down[i] - p_down[i_prev]).normalized();
						double side_dir_dot = abs(side_dir1.dot(side_dir2));// the closer to 1.0, the more parallel they are, only process it when they are parallel enough
						if (min(distance_i_prev_to_side, distance_j_next_to_side) > thin_edge_threshold ||
							side_dir_dot < 1.0 - 1e-2)
						{
							// this edge is not suitable for constructing thin piece, skip it
							edge_to_process[i] = false;

						}
						else
						{
							edge_to_process[i] = true;
							normal_process[i] = false;
							// set the 2-ring neighboring edges to be not processed
							// 1-ring neighbors
							if (j != -1)
							{
								normal_process[j] = false;
								edge_to_process[j] = false;
							}
							if (i_prev != -1)
							{
								normal_process[i_prev] = false;
								edge_to_process[i_prev] = false;
							}
							// 2-ring neighbors
							if (j_next != -1)
							{
								edge_to_process[j_next] = false;
							}
							int i_prev2 = idx_prev(i_prev);
							if (i_prev2 != -1)
							{
								edge_to_process[i_prev2] = false;
							}
						}
					}
				}
				else
				{
					edge_to_process[i] = false;
				}
			}
		}
		// one more pass to process
		for (int i = 0; i < (int)N; ++i) {
			int j = idx_next(i);
			if (j == -1) continue;
			// notice that triangle has one edge (down_j, down_i) reversed order to ensure correct normal direction
			// triangle: (down_j, down_i, center)
			auto di = down_vid[i];
			auto dj = down_vid[j];

			// if this edge is not specially processed, construct the triangle normally
			if (edge_to_process[i] == false && normal_process[i] == true)
			{
				// construct it the normal way: merge to inward_merged_vid
				// notice that triangle has one edge (down_j, down_i) reversed order to ensure correct normal direction
				// triangle: (down_j, down_i, center)

				if (di != dj)
				{
					swept_mesh_plus.add_face(dj, di, inward_merged_vid);
				}
			}
			else if (edge_to_process[i] == true && normal_process[i] == false)
			{
				int j_next = idx_next(j);
				int i_prev = idx_prev(i);
				if (j_next == -1 || i_prev == -1)
				{
					cout << "@@@@@@@@@@@@@@@@@@@@@@@@@ERROR@@@@@@@@@@@@@@@@@@@@@@@@@ContactModel::BuildPartMeshes_Closed: logic error in thin piece construction." << endl;
					continue;
				}
				// add a quad face: (p_down[i_prev], p_down[i], p_down[j], p_down[j_next])
				// but the orientaion should be reversed to the polyline direction
				vector<OpenPolyMesh::VertexHandle> quad_base_vids;
				quad_base_vids.push_back(down_vid[i_prev]);
				quad_base_vids.push_back(down_vid[i]);
				quad_base_vids.push_back(down_vid[j]);
				quad_base_vids.push_back(down_vid[j_next]);
				reverse(quad_base_vids.begin(), quad_base_vids.end());
				swept_mesh_plus.add_face(quad_base_vids);
				// the apex is inward_merged_vid
				OpenPolyMesh thin_piece;
				vector<OpenPolyMesh::VertexHandle> quad_base_vhandles;
				quad_base_vhandles.reserve(quad_base_vids.size());

				// add a triangle face (j_next, i_prev, merged_center)
				swept_mesh_plus.add_face(down_vid[j_next], down_vid[i_prev], inward_merged_vid);
			}
			else if (edge_to_process[i] == true && normal_process[i] == true)
			{
				cout << "@@@@@@@@@@@@@@@@@@@@@@@@@ERROR@@@@@@@@@@@@@@@@@@@@@@@@@ContactModel::BuildPartMeshes_Closed: logic error in thin piece construction." << endl;
			}
		}

		// ========================================================================================================================
		// detecting and removing the thin pieces when an edge length is too small
		// ========================================================================================================================
		if (0)
		{
			// construt the quadrilateral pyramid locally like 3. above, and remove them later by boolean operation
			for (int i = 0; i < (int)N; ++i) {
				int j = idx_next(i);
				if (j == -1) continue;

				// triangle: ( down_i, down_j, center)
				auto di = down_vid[i];
				auto dj = down_vid[j];
				double edge_length = (p_down[i] - p_down[j]).norm();
				if (di != dj && edge_length < thin_edge_threshold)
				{
					int j_next = idx_next(j);
					int i_prev = idx_prev(i);
					double edge_length2 = (p_down[i_prev] - p_down[j_next]).norm();
					double side_edge_length1 = (p_down[i_prev] - p_down[i]).norm();
					double side_edge_length2 = (p_down[j_next] - p_down[j]).norm();
					if (edge_length2 > min(side_edge_length1, side_edge_length2))
					{
						// this edge is not suitable for constructing thin piece, skip it
						continue;
					}

					if (_render != nullptr)
					{// add to render the edge, and the endpoints
						_render->AddEdge(p_down[i], p_down[j], Eigen::Vector3d(1.0, 0.0, 1.0));
						_render->AddPoint(p_down[i], Eigen::Vector3d(1.0, 0.0, 1.0));
						_render->AddPoint(p_down[j], Eigen::Vector3d(1.0, 0.0, 1.0));
					}

					double offset_distance = 1e-4;

					// the quadrilateral base of the pyramid is (p_down[i_prev], p_down[i], p_down[j], p_down[j_next])
					// but the orientaion should be reversed to the polyline direction
					vector<OpenPolyMesh::VertexHandle> quad_base_vids;
					if (i_prev != -1 && !is_downward_collapsed[i_prev])
						quad_base_vids.push_back(down_vid[i_prev]);
					quad_base_vids.push_back(down_vid[i]);
					quad_base_vids.push_back(down_vid[j]);
					if (j_next != -1 && !is_downward_collapsed[j_next])
						quad_base_vids.push_back(down_vid[j_next]);
					// the apex is inward_merged_vid
					OpenPolyMesh thin_piece;
					vector<OpenPolyMesh::VertexHandle> quad_base_vhandles;
					quad_base_vhandles.reserve(quad_base_vids.size());
					// add base vertices
					for (auto& vh : quad_base_vids)
					{
						OpenPolyMesh::Point p = swept_mesh_plus.point(vh);
						quad_base_vhandles.push_back(thin_piece.add_vertex(p));
					}
					Eigen::Vector3d quad_center(0.0, 0.0, 0.0);
					for (auto& vh : quad_base_vhandles)
					{
						OpenPolyMesh::Point p = thin_piece.point(vh);
						Eigen::Vector3d p_eig(p[0], p[1], p[2]);
						quad_center += p_eig;
					}
					quad_center = quad_center / (double)(quad_base_vhandles.size());
					// add apex vertex
					OpenPolyMesh::Point p_apex = swept_mesh_plus.point(inward_merged_vid);
					//extend apex a bit outward along the direction from quad center to apex
					{
						Eigen::Vector3d p_apex_eig(p_apex[0], p_apex[1], p_apex[2]);
						Eigen::Vector3d dir = (p_apex_eig - quad_center).normalized();
						p_apex_eig = p_apex_eig + dir * offset_distance;
						p_apex = OpenPolyMesh::Point(p_apex_eig[0], p_apex_eig[1], p_apex_eig[2]);
					}
					OpenPolyMesh::VertexHandle apex_vh = thin_piece.add_vertex(p_apex);
					// add base face
					//reverse(quad_base_vhandles.begin(), quad_base_vhandles.end());
					thin_piece.add_face(quad_base_vhandles);
					// add side faces
					int base_size = quad_base_vhandles.size();
					for (int k = 0; k < base_size; k++)
					{
						OpenPolyMesh::VertexHandle vh0 = quad_base_vhandles[k];
						OpenPolyMesh::VertexHandle vh1 = quad_base_vhandles[(k + 1) % base_size];
						thin_piece.add_face(vh1, vh0, apex_vh);
					}

					// lastly, offset the thin piece a bit outward along the normal direction to avoid numerical issue during boolean operation
					if (!thin_piece.has_face_normals())
					{
						thin_piece.request_face_normals();
					}
					thin_piece.update_face_normals();
					if (!thin_piece.has_vertex_normals())
					{
						thin_piece.request_vertex_normals();
					}
					thin_piece.update_vertex_normals();
					for (auto v_it = thin_piece.vertices_begin(); v_it != thin_piece.vertices_end(); ++v_it)
					{
						OpenPolyMesh::Point p = thin_piece.point(*v_it);
						OpenPolyMesh::Normal n = thin_piece.normal(*v_it);
						Eigen::Vector3d p_eig(p[0], p[1], p[2]);
						Eigen::Vector3d n_eig(n[0], n[1], n[2]);
						p_eig = p_eig + n_eig * offset_distance;
						thin_piece.set_point(*v_it, OpenPolyMesh::Point(p_eig[0], p_eig[1], p_eig[2]));
					}

					thin_piece_to_remove_all[iPart].push_back(thin_piece);

				}

			}
		}

		if (_swept_meshes != nullptr && output_swept_mesh_is_full)
		{
			_swept_meshes->push_back(swept_mesh_plus);
			//// add all thin pieces to _swept_meshes for visualization
			//for (int iThin = 0; iThin < (int)thin_piece_to_remove_all[iPart].size(); iThin++)
			//{
			//	_swept_meshes->push_back(thin_piece_to_remove_all[iPart][iThin]);
			//}

		}

		swept_mesh_plus_all[iPart] = swept_mesh_plus;
	}

	// =========================================================================================================
	// 3. for each part, intersect the swept mesh with the global shape to get final part mesh
	// =========================================================================================================
	Eigen::MatrixXd global_shape_vertices;
	Eigen::MatrixXi global_shape_faces;
	PolyMesh2Matrix(*_global_shape, global_shape_vertices, global_shape_faces);
	vector<Eigen::MatrixXd> center_decomposed_vertices;
	vector<Eigen::MatrixXi> center_decomposed_faces;
	double crop_radius = -1.0;//initialize
	bool is_crop_center = false;
	if (_crop_center_sphere >= 0.0)
	{
		is_crop_center = true;
		if (_crop_center_sphere > 0.0)
		{
			crop_radius = _crop_center_sphere;
		}
		else
		{
			crop_radius = max_distance_to_center + 1e-3;
		}

		if (plane_center_.norm() > 1e-8)
		{
			cout << "ERROR!!!!!!!!!!! ContactModel::BuildPartMeshes_Closed: when cropping center sphere, the plane center should be at origin! while plane_center_ = " <<
				plane_center_ << endl;
		}

		OpenPolyMesh center_sphere_mesh = *base_surface_;
		// the input sphere should be a sphere with radius 0.5 centered at origin
		// scale the sphere to crop_radius
		for (auto v_it = center_sphere_mesh.vertices_begin(); v_it != center_sphere_mesh.vertices_end(); ++v_it)
		{
			OpenPolyMesh::Point p = center_sphere_mesh.point(*v_it);
			Eigen::Vector3d p_eig(p[0], p[1], p[2]);
			p_eig = p_eig * crop_radius * 2.0;
			center_sphere_mesh.set_point(*v_it, OpenPolyMesh::Point(p_eig[0], p_eig[1], p_eig[2]));
		}

		meshhelp::MeshBoolean mesh_boolean;
		Eigen::MatrixXd center_sphere_mesh_vertices;
		Eigen::MatrixXi center_sphere_mesh_faces;
		PolyMesh2Matrix(center_sphere_mesh, center_sphere_mesh_vertices, center_sphere_mesh_faces);
		Eigen::MatrixXd cropped_global_vertices;
		Eigen::MatrixXi cropped_global_faces;
		mesh_boolean.MeshMinus(global_shape_vertices, global_shape_faces,
			center_sphere_mesh_vertices, center_sphere_mesh_faces,
			/*out*/ cropped_global_vertices, cropped_global_faces);
		// update global shape vertices and faces
		global_shape_vertices = cropped_global_vertices;
		global_shape_faces = cropped_global_faces;

		//bool success = BuildInitialDecomposeMeshes(center_decomposed_vertices, center_decomposed_faces, _render, _swept_meshes, _log_info);
		//// scaling the center decomposed meshes according to crop_radius
		//if (!success)
		//{
		//	if (_log_info)
		//		cout << "ContactModel::BuildPartMeshes_Closed: failed to build initial center decomposed meshes " << endl;
		//}
		center_decomposed_vertices = *_center_decomposed_vertices;
		center_decomposed_faces = *_center_decomposed_faces;
		if (center_decomposed_vertices.size() != part_graph_->GetPartNum() || center_decomposed_faces.size() != part_graph_->GetPartNum())
		{
			if (_log_info)
				cout << "ContactModel::BuildPartMeshes_Closed: center_decomposed_vertices/faces size incorrect! " << endl;
			is_crop_center = false;
		}
		double center_decomposed_small_radius = crop_radius /*+ 1e-3*/;// add a small value to avoid numerical issue when union operation
		for (int iPart = 0; iPart < part_graph_->GetPartNum(); iPart++)
		{
			for (int iV = 0; iV < center_decomposed_vertices[iPart].rows(); iV++)
			{
				Eigen::Vector3d p_eig = center_decomposed_vertices[iPart].row(iV);
				p_eig = p_eig * center_decomposed_small_radius * 2.0;// same way as above
				center_decomposed_vertices[iPart].row(iV) = p_eig;
			}
		}
	}
	
	_part_meshes.resize(part_graph_->GetPartNum());
	if (0) // non-parallel version
	{
		for (int iPart = part_start; iPart < part_graph_->GetPartNum(); iPart++)
		{
			// intersect with global_shape surface to get final part mesh
			meshhelp::MeshBoolean mesh_boolean;
			// convert swept_mesh_plus to matrix type
			Eigen::MatrixXd swept_mesh_plus_vertices;
			Eigen::MatrixXi swept_mesh_plus_faces;
			PolyMesh2Matrix(swept_mesh_plus_all[iPart], swept_mesh_plus_vertices, swept_mesh_plus_faces);
			// compute output part mesh
			Eigen::MatrixXd part_vertices;
			Eigen::MatrixXi part_faces;
			mesh_boolean.MeshIntersect(global_shape_vertices, global_shape_faces,
				swept_mesh_plus_vertices, swept_mesh_plus_faces, /*out*/ part_vertices, part_faces);


			// finally, crop the thin pieces from the part mesh
			for (const auto& thin_piece : thin_piece_to_remove_all[iPart])
			{
				// convert thin_piece to matrix type
				Eigen::MatrixXd thin_piece_vertices;
				Eigen::MatrixXi thin_piece_faces;
				PolyMesh2Matrix(thin_piece, thin_piece_vertices, thin_piece_faces);
				// compute output part mesh
				Eigen::MatrixXd cropped_part_vertices;
				Eigen::MatrixXi cropped_part_faces;
				mesh_boolean.MeshMinus(part_vertices, part_faces,
					thin_piece_vertices, thin_piece_faces,
					/*out*/ cropped_part_vertices, cropped_part_faces);
				// update part mesh
				part_vertices = cropped_part_vertices;
				part_faces = cropped_part_faces;
			}

			if (is_crop_center) // union the initial center decomposed mesh, so that the part mesh will have a clean center region
			{
				// further intersect with center_decomposed mesh to get final part mesh
				Eigen::MatrixXd add_initial_decompose_part_vertices;
				Eigen::MatrixXi add_initial_decompose_part_faces;
				mesh_boolean.MeshUnion(part_vertices, part_faces,
					center_decomposed_vertices[iPart], center_decomposed_faces[iPart],
					/*out*/ add_initial_decompose_part_vertices, add_initial_decompose_part_faces);
				// update part mesh
				part_vertices = add_initial_decompose_part_vertices;
				part_faces = add_initial_decompose_part_faces;
			}

			Matrix2PolyMesh(_part_meshes[iPart], part_vertices, part_faces);
		}
	}
	else
	{
		igl::parallel_for(part_graph_->GetPartNum(), [&](int iPart)
			{
				meshhelp::MeshBoolean mesh_boolean;

				// convert swept_mesh_plus to matrix type
				Eigen::MatrixXd swept_mesh_plus_vertices;
				Eigen::MatrixXi swept_mesh_plus_faces;
				PolyMesh2Matrix(swept_mesh_plus_all[iPart], swept_mesh_plus_vertices, swept_mesh_plus_faces);

				// compute output part mesh
				Eigen::MatrixXd part_vertices;
				Eigen::MatrixXi part_faces;
				mesh_boolean.MeshIntersect(global_shape_vertices, global_shape_faces,
					swept_mesh_plus_vertices, swept_mesh_plus_faces,
					/*out*/ part_vertices, part_faces);

				// crop thin pieces
				for (const auto& thin_piece : thin_piece_to_remove_all[iPart])
				{
					Eigen::MatrixXd thin_piece_vertices;
					Eigen::MatrixXi thin_piece_faces;
					PolyMesh2Matrix(thin_piece, thin_piece_vertices, thin_piece_faces);

					Eigen::MatrixXd cropped_part_vertices;
					Eigen::MatrixXi cropped_part_faces;
					mesh_boolean.MeshMinus(part_vertices, part_faces,
						thin_piece_vertices, thin_piece_faces,
						/*out*/ cropped_part_vertices, cropped_part_faces);

					part_vertices = cropped_part_vertices;
					part_faces = cropped_part_faces;
				}

				// union with initial decomposed parts to fill the cropped gap
				if (is_crop_center && _union_center_decomposed)
				{
					Eigen::MatrixXd add_initial_decompose_part_vertices;
					Eigen::MatrixXi add_initial_decompose_part_faces;
					mesh_boolean.MeshUnion(part_vertices, part_faces,
						center_decomposed_vertices[iPart], center_decomposed_faces[iPart],
						/*out*/ add_initial_decompose_part_vertices, add_initial_decompose_part_faces);

					part_vertices = add_initial_decompose_part_vertices;
					part_faces = add_initial_decompose_part_faces;
				}

				Matrix2PolyMesh(_part_meshes[iPart], part_vertices, part_faces);

			}, /*granularity*/ 1); // granularity control the number of tasks created for each thread
	}
	// check if a part is not closed, return false
	for (int iPart = part_start; iPart < part_graph_->GetPartNum(); iPart++)
	{
		if (!IsMeshClosed(_part_meshes[iPart]))
		{
			if (_log_info)
				cout << "ContactModel::BuildPartMeshes_Closed: part mesh " << iPart << " is not closed!" << endl;
			return false;
		}
	}
	return true;
}

bool ContactModel::BuildPartContacts(vector<SurfaceMesh>& _part_contacts, RenderElements* _render, bool _log_info, double _construction_max_offset, double _thin_edge_threshold)
{
	vector<vector<Eigen::Vector3d>> polyline_chain;
	vector<vector<Eigen::Vector3d>> vertex_offset_direction;
	vector<vector<double>> upward_offsets;
	vector<vector<double>> downward_offsets;
	vector<vector<bool>> _is_upward_collapsed;
	vector<vector<bool>> _is_downward_collapsed;
	return BuildPartContacts(_part_contacts, polyline_chain, vertex_offset_direction,
		upward_offsets, downward_offsets, _is_upward_collapsed, _is_downward_collapsed, _render, _log_info, _construction_max_offset, _thin_edge_threshold);
}

bool ContactModel::BuildInitialDecomposeMeshes(const OpenPolyMesh& _global_shape, vector<OpenPolyMesh>& _initial_part_meshes, RenderElements* _render, vector<OpenPolyMesh>* _swept_meshes, bool _log_info) const
{
	vector<Eigen::MatrixXd> parts_vertices;
	vector<Eigen::MatrixXi> parts_faces;
	bool success = BuildInitialDecomposeMeshes(_global_shape, parts_vertices, parts_faces, _render, _swept_meshes, _log_info);

	if (success)
	{
		_initial_part_meshes.resize(parts_vertices.size());
		for (int i = 0; i < parts_vertices.size(); i++)
		{
			Matrix2PolyMesh(_initial_part_meshes[i], parts_vertices[i], parts_faces[i]);
		}
	}

	return success;
}

bool ContactModel::BuildInitialDecomposeMeshes(const OpenPolyMesh& _global_shape, vector<Eigen::MatrixXd>& _parts_vertices, vector<Eigen::MatrixXi>& _parts_faces,
	RenderElements* _render, vector<OpenPolyMesh>* _swept_meshes, bool _log_info) const
{
	// follows the BuildPartMeshes_Closed function structure

	vector<vector<Eigen::Vector3d>> polyline_chain_all;
	vector<vector<Eigen::Vector3d>> vertex_offset_direction_all;
	vector<vector<double>> upward_offsets_all;
	vector<vector<double>> downward_offsets_all;
	vector<vector<bool>> is_upward_collapsed_all;
	vector<vector<bool>> is_downward_collapsed_all;
	{
		// follows the BuildPartContacts function structure

		double max_offset = 0.05;
		// ==========================================================================
		// find the offset distances for each contact polyline point
		// iteration is to adjust adaptively to avoid collisions
		// ==========================================================================

		vector<vector<double>> upward_offsets_locals(initial_contact_polyline_.size());
		vector<vector<double>> downward_offsets_locals(initial_contact_polyline_.size());
		vector<vector<bool>> is_upward_collapsed_locals(initial_contact_polyline_.size());
		vector<vector<bool>> is_downward_collapsed_locals(initial_contact_polyline_.size());
		vector<vector<Eigen::Vector3d>> all_polyline_points(initial_contact_polyline_.size());
		vector<vector<Eigen::Vector3d>> vertex_offset_locals(initial_contact_polyline_.size());
		for (int iContact = 0; iContact < initial_contact_polyline_.size(); iContact++)
		{
			const vector<Eigen::Vector3d>& contact_polyline = initial_contact_polyline_[iContact];
			// gather points 
			vector<Eigen::Vector3d>& polyline_points = all_polyline_points[iContact];// size = 2 * contact_polyline.num_key_ + 2
			polyline_points = contact_polyline;
		}

		// ==========================================================================
		// offset each contact polyline separately
		// ==========================================================================

		vector<SurfaceMesh> part_contact_meshes(initial_contact_polyline_.size());
		for (int iContact = 0; iContact < initial_contact_polyline_.size(); iContact++)
		{
			// offset this contact polyline
			const vector<Eigen::Vector3d>& contact_polyline = initial_contact_polyline_[iContact];

			vector<bool> edge_parallel_local(contact_polyline.size() - 1, false);
			const vector<Eigen::Vector3d>& polyline_points = all_polyline_points[iContact];
			vector<Eigen::Vector3d> vertex_offset(contact_polyline.size());
			// every vertex offset toward plane center
			for (int i = 0; i < contact_polyline.size(); i++)
			{
				Eigen::Vector3d dir = (plane_center_ - contact_polyline[i]).normalized();
				vertex_offset[i] = dir;
			}
			vertex_offset_locals[iContact] = vertex_offset;

			// offset 
			bool is_closed = false;// one polyline is always open
			bool test_intersection = false;
			OffsetPolylines(polyline_points, is_closed, vertex_offset, edge_parallel_local, part_contact_meshes[iContact],
				upward_offsets_locals[iContact], downward_offsets_locals[iContact],
				is_upward_collapsed_locals[iContact], is_downward_collapsed_locals[iContact],
				max_offset, _render, test_intersection);
		}


		// chain the offset polylines together for each part according to part_boundary_
		int part_num = part_boundary_.size();
		polyline_chain_all.resize(part_num);
		vertex_offset_direction_all.resize(part_num);
		upward_offsets_all.resize(part_num);
		downward_offsets_all.resize(part_num);
		is_upward_collapsed_all.resize(part_num);
		is_downward_collapsed_all.resize(part_num);
		for (int iPart = 0; iPart < part_num; iPart++)
		{
			const vector<std::pair<int, bool>>& part_boundary = part_boundary_[iPart];
			vector<Eigen::Vector3d> polyline_chain;
			vector<Eigen::Vector3d> vertex_offset_direction;
			vector<double> upward_offsets_part;
			vector<double> downward_offsets_part;
			vector<bool> is_upward_collapsed_part;
			vector<bool> is_downward_collapsed_part;
			for (int iPoly = 0; iPoly < part_boundary.size(); iPoly++)
			{
				// gather points 
				vector<Eigen::Vector3d> polyline_points = all_polyline_points[part_boundary[iPoly].first];// size = 2 * contact_polyline.num_key_ + 2
				vector<Eigen::Vector3d> vertex_offset = vertex_offset_locals[part_boundary[iPoly].first];
				vector<double> upward_offsets_polyline = upward_offsets_locals[part_boundary[iPoly].first];
				vector<double> downward_offsets_polyline = downward_offsets_locals[part_boundary[iPoly].first];
				vector<bool> is_upward_collapsed_polyline = is_upward_collapsed_locals[part_boundary[iPoly].first];
				vector<bool> is_downward_collapsed_polyline = is_downward_collapsed_locals[part_boundary[iPoly].first];
				if (part_boundary[iPoly].second == false)
				{
					// reverse the polyline points and offset directions
					std::reverse(polyline_points.begin(), polyline_points.end());
					std::reverse(vertex_offset.begin(), vertex_offset.end());
					std::reverse(upward_offsets_polyline.begin(), upward_offsets_polyline.end());
					std::reverse(downward_offsets_polyline.begin(), downward_offsets_polyline.end());
					std::reverse(is_upward_collapsed_polyline.begin(), is_upward_collapsed_polyline.end());
					std::reverse(is_downward_collapsed_polyline.begin(), is_downward_collapsed_polyline.end());
				}

				// add to polygon

				// polylines, skip the last point to avoid duplication
				for (size_t i = 0; i < polyline_points.size() - 1; i++)
				{
					polyline_chain.push_back(polyline_points[i]);
					vertex_offset_direction.push_back(vertex_offset[i]);
					upward_offsets_part.push_back(upward_offsets_polyline[i]);
					downward_offsets_part.push_back(downward_offsets_polyline[i]);
					is_upward_collapsed_part.push_back(is_upward_collapsed_polyline[i]);
					is_downward_collapsed_part.push_back(is_downward_collapsed_polyline[i]);
				}
				if (!is_part_closed_[iPart] && iPoly == part_boundary.size() - 1)
				{
					// last polyline of a open part, add last point
					polyline_chain.push_back(polyline_points.back());
					vertex_offset_direction.push_back(vertex_offset.back());
					upward_offsets_part.push_back(upward_offsets_polyline.back());
					downward_offsets_part.push_back(downward_offsets_polyline.back());
					is_upward_collapsed_part.push_back(is_upward_collapsed_polyline.back());
					is_downward_collapsed_part.push_back(is_downward_collapsed_polyline.back());
				}
			}
			polyline_chain_all[iPart] = polyline_chain;
			vertex_offset_direction_all[iPart] = vertex_offset_direction;
			upward_offsets_all[iPart] = upward_offsets_part;
			downward_offsets_all[iPart] = downward_offsets_part;
			is_upward_collapsed_all[iPart] = is_upward_collapsed_part;
			is_downward_collapsed_all[iPart] = is_downward_collapsed_part;
		}

	}

	{
		// =========================================================================================================
		// 2. for each part, build the swept mesh that connects contact polyline to outer merged point and inner merged point
		// =========================================================================================================

		double large_radius = large_radius_;
		vector<OpenPolyMesh> swept_mesh_plus_all(part_graph_->GetPartNum());// this is a volume that connects the part contact polyline to the outer merged point and inner merged point
		for (int iPart = 0; iPart < part_graph_->GetPartNum(); iPart++)
		{
			const vector<Eigen::Vector3d>& polyline_chain = polyline_chain_all[iPart];
			const vector<Eigen::Vector3d> vertex_offset_direction = vertex_offset_direction_all[iPart];
			const vector<double>& upward_offsets = upward_offsets_all[iPart];
			const vector<double>& downward_offsets = downward_offsets_all[iPart];
			const vector<bool>& is_upward_collapsed = is_upward_collapsed_all[iPart];
			const vector<bool>& is_downward_collapsed = is_downward_collapsed_all[iPart];

			size_t N = polyline_chain.size();// number of vertices
			// helpers for index wrap
			auto idx_prev = [&](int i)->int {
				if (i == 0) return is_part_closed_[iPart] ? (int)N - 1 : -1;
				return i - 1;
				};
			auto idx_next = [&](int i)->int {
				if (i == (int)N - 1) return is_part_closed_[iPart] ? 0 : -1;
				return i + 1;
				};

			// top polylines extend outward away from origin, then merge to a point
			// bottom polylines extend inward toward origin
			OpenPolyMesh swept_mesh_plus;

			// ========================================================================================================================
			// 1. contact faces
			// ========================================================================================================================

			// We'll store vertex indices per original vertex and per direction to avoid duplications
			vector<OpenPolyMesh::VertexHandle> up_vid(N);
			vector<OpenPolyMesh::VertexHandle> down_vid(N);
			vector<Eigen::Vector3d> p_up(N);
			vector<Eigen::Vector3d> p_down(N);
			for (int i = 0; i < (int)N; ++i) {
				Eigen::Vector3d dir = vertex_offset_direction[i];
				double dn = dir.norm();
				Eigen::Vector3d dirn = dir.normalized();

				p_up[i] = polyline_chain[i] - dirn * upward_offsets[i];
				p_down[i] = polyline_chain[i] + dirn * downward_offsets[i];

				if (!is_upward_collapsed[i])
				{
					up_vid[i] = swept_mesh_plus.add_vertex(OpenPolyMesh::Point(p_up[i][0], p_up[i][1], p_up[i][2]));
				}

				if (!is_downward_collapsed[i])
				{
					down_vid[i] = swept_mesh_plus.add_vertex(OpenPolyMesh::Point(p_down[i][0], p_down[i][1], p_down[i][2]));
				}
			}
			// set the collapsed up_vid,down_vid to the next valid vertex to avoid invalid indices
			for (int i = 0; i < (int)N; ++i) {
				if (is_upward_collapsed[i]) {
					// find next valid up_vid
					int j = idx_next(i);
					while (j != -1 && is_upward_collapsed[j]) {
						j = idx_next(j);
					}
					if (j != -1) {
						up_vid[i] = up_vid[j];
					}
				}
				if (is_downward_collapsed[i]) {
					// find next valid down_vid
					int j = idx_next(i);
					while (j != -1 && is_downward_collapsed[j]) {
						j = idx_next(j);
					}
					if (j != -1) {
						down_vid[i] = down_vid[j];
					}
				}
			}

			// Create triangles for each edge, both directions
			for (int i = 0; i < (int)N; ++i) {
				int j = idx_next(i);
				if (j == -1) continue;

				// quad: (di, dj, up_j, up_i) -> two triangles (di, dj, up_j) and (di, up_j, up_i)
				auto di = down_vid[i];
				auto dj = down_vid[j];
				auto ui = up_vid[i];
				auto uj = up_vid[j];
				if (di != dj)
				{
					swept_mesh_plus.add_face(di, dj, uj);
				}

				if (ui != uj)
				{
					swept_mesh_plus.add_face(di, uj, ui);
				}
			}

			// ========================================================================================================================
			// 2. extending outward to a large radius and merging to a point
			// ========================================================================================================================

			// the upward extended points
			vector<OpenPolyMesh::VertexHandle> extended_up_vid(N);
			for (int i = 0; i < (int)N; ++i) {
				if (!is_upward_collapsed[i]) {
					Eigen::Vector3d dir = (p_up[i] - plane_center_).normalized();
					Eigen::Vector3d p_ext_up = p_up[i] + dir * large_radius;// the line is along the direction from plane center to p_up[i]
					extended_up_vid[i] = swept_mesh_plus.add_vertex(OpenPolyMesh::Point(p_ext_up[0], p_ext_up[1], p_ext_up[2]));
				}
			}
			// set the collapsed extended_up_vid to the next valid vertex to avoid invalid indices
			for (int i = 0; i < (int)N; ++i) {
				if (is_upward_collapsed[i]) {
					// find next valid extended_up_vid
					int j = idx_next(i);
					while (j != -1 && is_upward_collapsed[j]) {
						j = idx_next(j);
					}
					if (j != -1) {
						extended_up_vid[i] = extended_up_vid[j];
					}
				}
			}

			// Create triangles for each upward polyline edge
			for (int i = 0; i < (int)N; ++i) {
				int j = idx_next(i);
				if (j == -1) continue;
				// quad: (up_i, up_j, ext_up_j, ext_up_i) -> two triangles (up_i, up_j, ext_up_j) and (up_i, ext_up_j, ext_up_i)
				auto ui = up_vid[i];
				auto uj = up_vid[j];
				auto eui = extended_up_vid[i];
				auto euj = extended_up_vid[j];
				if (ui != uj)
				{
					swept_mesh_plus.add_face(ui, uj, euj);
				}
				if (eui != euj)
				{
					swept_mesh_plus.add_face(ui, euj, eui);
				}
			}

			// the merged point
			const Eigen::Vector3d part_velocity = (*part_graph_->GetPartVelocityPointer())[iPart].normalized();
			const Eigen::Vector3d merged_point = part_velocity * 1.5 * large_radius; // the merged point is along the part velocity direction
			OpenPolyMesh::VertexHandle merged_vid = swept_mesh_plus.add_vertex(OpenPolyMesh::Point(merged_point[0], merged_point[1], merged_point[2]));

			// create triangles connecting extended_up_vid to merged_vid
			for (int i = 0; i < (int)N; ++i) {
				int j = idx_next(i);
				if (j == -1) continue;
				// triangle: (ext_up_i, ext_up_j, merged)
				auto eui = extended_up_vid[i];
				auto euj = extended_up_vid[j];
				if (eui != euj)
				{
					swept_mesh_plus.add_face(eui, euj, merged_vid);
				}
			}

			// ========================================================================================================================
			// 3. extending inward to a small sphere: center as plane center, radius = small_radius
			// different from upward extension, it's like merging to different points on the small sphere
			// ========================================================================================================================
			// create triangles connecting down_vid to the merged point on the small sphere
			const Eigen::Vector3d inward_merged_point = plane_center_; // the merged point is along the part velocity direction
			OpenPolyMesh::VertexHandle inward_merged_vid = swept_mesh_plus.add_vertex(OpenPolyMesh::Point(inward_merged_point[0], inward_merged_point[1], inward_merged_point[2]));
			for (int i = 0; i < (int)N; ++i) {
				int j = idx_next(i);
				if (j == -1) continue;
				// notice that triangle has one edge (down_j, down_i) reversed order to ensure correct normal direction
				// triangle: (down_j, down_i, center)
				auto di = down_vid[i];
				auto dj = down_vid[j];
				if (di != dj)
				{
					swept_mesh_plus.add_face(dj, di, inward_merged_vid);
				}
			}
			swept_mesh_plus_all[iPart] = swept_mesh_plus;
		}

		// =========================================================================================================
		// 3. for each part, intersect the swept mesh with the global shape to get final part mesh
		// =========================================================================================================
		Eigen::MatrixXd global_shape_vertices;
		Eigen::MatrixXi global_shape_faces;
		PolyMesh2Matrix(_global_shape, global_shape_vertices, global_shape_faces);

		_parts_vertices.resize(part_graph_->GetPartNum());
		_parts_faces.resize(part_graph_->GetPartNum());
		for (int iPart = 0; iPart < part_graph_->GetPartNum(); iPart++)
		{
			// intersect with global_shape surface to get final part mesh
			meshhelp::MeshBoolean mesh_boolean;
			// convert swept_mesh_plus to matrix type
			Eigen::MatrixXd swept_mesh_plus_vertices;
			Eigen::MatrixXi swept_mesh_plus_faces;
			PolyMesh2Matrix(swept_mesh_plus_all[iPart], swept_mesh_plus_vertices, swept_mesh_plus_faces);
			// compute output part mesh
			mesh_boolean.MeshIntersect(global_shape_vertices, global_shape_faces,
				swept_mesh_plus_vertices, swept_mesh_plus_faces, /*out*/ _parts_vertices[iPart], _parts_faces[iPart]);
		}
	}
	return true;
}

vector<vector<const ContactModel::KeyContact*>> ContactModel::GetKeyContacts() const
{
	vector<vector<const ContactModel::KeyContact*>> key_contacts(all_contact_pairs_.size());
	for (size_t i = 0; i < all_contact_pairs_.size(); i++)
	{
		key_contacts[i].resize(contact_polyline_[i].key_contacts_.size());
		for (size_t j = 0; j < contact_polyline_[i].key_contacts_.size(); j++)
		{
			key_contacts[i][j] = &contact_polyline_[i].key_contacts_[j];
		}
	}
	return key_contacts;
}

const vector<ContactModel::ContactPolyline>* ContactModel::GetContactPolylines() const
{
	return &contact_polyline_;
}

const vector<ContactModel::JunctionPoint>* ContactModel::GetJunctionPoints() const
{
	return &junction_points_;
}

bool ContactModel::IsClosed() const
{
	return is_closed_;
}

void ContactModel::UpdateKeyContactCenterNAxis_NotEvenUpdateItself(int _pair_id, int _contact_id, double _t, double _offset_up_down)
{
	const int& i = _pair_id;
	const int& iKey = _contact_id;

	contact_polyline_[i].key_contacts_[iKey].t_ = _t;
	contact_polyline_[i].key_contacts_[iKey].offset_up_down_ = _offset_up_down;

	Eigen::Vector3d polyline_t;
	int center_segment;
	FindPointOnPolyline(/* input */ _t, initial_contact_polyline_[i], full_lengths_[i],
		/* output */polyline_t, center_segment);

	// compute axis_x_ and axis_y_
	// normal at the center point is computed as the average of the normals of the two faces sharing the edge
	assert(center_segment >= 0 && center_segment < initial_contact_edges_[i].size());
	OpenMesh::HalfedgeHandle heh = initial_contact_edges_[i][center_segment];
	OpenMesh::FaceHandle fh1 = base_surface_->face_handle(heh);
	OpenMesh::FaceHandle fh2 = base_surface_->opposite_face_handle(heh);
	Eigen::Vector3d normal(0, 0, 0);
	if (fh1.is_valid())
	{
		auto fn1 = base_surface_->normal(fh1);
		Eigen::Vector3d fn1_eig(fn1[0], fn1[1], fn1[2]);
		normal += fn1_eig;
	}
	if (fh2.is_valid())
	{
		auto fn2 = base_surface_->normal(fh2);
		Eigen::Vector3d fn2_eig(fn2[0], fn2[1], fn2[2]);
		normal += fn2_eig;
	}
	normal.normalize();

	Eigen::Vector3d axis_x = contact_polyline_[i].key_contacts_[iKey].relative_velocity_.cross(normal);
	if (axis_x.norm() < 1e-5)
	{
		cout << "WARNING!!!!!!!!!!! ContactModel::UpdateKeyContactCenterNAxis_NotEvenUpdateItself: contact_polyline_["<<i<<"].key_contacts_["<<iKey<<"].relative_velocity_ is parallel to vertex normal!" << endl;
		
	}
	axis_x.normalize();
	Eigen::Vector3d axis_y = normal - normal.dot(contact_polyline_[i].key_contacts_[iKey].relative_velocity_) * contact_polyline_[i].key_contacts_[iKey].relative_velocity_;
	axis_y.normalize();
	contact_polyline_[i].key_contacts_[iKey].axis_x_ = axis_x;
	contact_polyline_[i].key_contacts_[iKey].axis_y_ = axis_y;
	// decide axis_x orientation based on key_orientation_ and initial polyline direction
	// if key_orientation is true, then axis_x should pointing to the opposite direction(dot product is negative) of the initial polyline direction
	// if key_orientation is false, then axis_x should pointing to the same direction(dot product is positive) of the initial polyline direction
	Eigen::Vector3d initial_dir = initial_contact_polyline_[i][center_segment + 1] - initial_contact_polyline_[i][center_segment];
	initial_dir.normalize();
	double dot_product = axis_x.dot(initial_dir);
	if (contact_polyline_[i].key_orientation_[iKey] == true)
	{
		// axis_x should point to the opposite direction of initial_dir
		if (dot_product > 0.0)
		{
			axis_x = -axis_x;
			contact_polyline_[i].key_contacts_[iKey].axis_x_ = axis_x;
		}
	}
	else
	{
		// axis_x should point to the same direction of initial_dir
		if (dot_product < 0.0)
		{
			axis_x = -axis_x;
			contact_polyline_[i].key_contacts_[iKey].axis_x_ = axis_x;
		}
	}

	Eigen::Vector3d center = polyline_t
		+ contact_polyline_[i].key_contacts_[iKey].offset_up_down_ * contact_polyline_[i].key_contacts_[iKey].axis_y_;
	contact_polyline_[i].key_contacts_[iKey].center_ = center;
}

bool ContactModel::BuildPartContacts(vector<SurfaceMesh>& _part_contacts,
	vector<vector<Eigen::Vector3d>>& _polyline_chain,
	vector<vector<Eigen::Vector3d>>& _vertex_offset_direction,
	vector<vector<double>>& _upward_offsets, vector<vector<double>>& _downward_offsets, vector<vector<bool>>& _is_upward_collapsed,
	vector<vector<bool>>& _is_downward_collapsed,
	RenderElements* _render, bool _log_info, double _construction_max_offset, double _thin_edge_threshold)
{
	// idea is to offset each contact polyline separately, 
	// then chain them together according to part_boundary_ for each part
	// so handling junction is to be considered in chaining process

	bool success = false;
	double max_offset = _construction_max_offset;
	double min_offset = 0.15;
	//cout << "ContactModel::BuildPartContacts: max_offset = " << max_offset << endl;
	int max_iter = 100;//30;//50;//10;//   3; // 
	if (part_graph_->GetPartNum() > 6)
	{
		max_iter = 500;
	}

	// ==========================================================================
	// find the offset distances for each contact polyline point
	// iteration is to adjust adaptively to avoid collisions
	// ==========================================================================

	vector<vector<double>> upward_offsets_locals(contact_polyline_.size());
	vector<vector<double>> downward_offsets_locals(contact_polyline_.size());
	vector<vector<bool>> is_upward_collapsed_locals(contact_polyline_.size());
	vector<vector<bool>> is_downward_collapsed_locals(contact_polyline_.size());
	vector<vector<Eigen::Vector3d>> all_polyline_points(contact_polyline_.size());
	for (int iContact = 0; iContact < contact_polyline_.size(); iContact++)
	{
		const ContactPolyline& contact_polyline = contact_polyline_[iContact];
		// gather points 
		vector<Eigen::Vector3d>& polyline_points = all_polyline_points[iContact];// size = 2 * contact_polyline.num_key_ + 2
		// start point
		polyline_points.push_back(*contact_polyline.start_position_);
		// key points
		for (int iKey = 0; iKey < contact_polyline.num_key_; iKey++)
		{
			polyline_points.push_back(contact_polyline.key_lines_[iKey][0]);
			polyline_points.push_back(contact_polyline.key_lines_[iKey][1]);
		}
		// end point
		polyline_points.push_back(*contact_polyline.end_position_);
	}

	vector<vector<double>> current_offset_distance(contact_polyline_.size());// inner vector size = number of points in that polyline = 2 * contact_polyline.num_key_ + 2
	vector<vector<double>> offset_lower_bound(contact_polyline_.size());
	vector<vector<double>> offset_upper_bound(contact_polyline_.size());
	for (int i = 0; i < contact_polyline_.size(); i++)
	{
		int num_points = 2 * contact_polyline_[i].num_key_ + 2;
		current_offset_distance[i].resize(num_points, max_offset);
		offset_lower_bound[i].resize(num_points, min_offset);
		offset_upper_bound[i].resize(num_points, max_offset);
	}
	for (int iIter = 0; iIter < max_iter; iIter++)
	{
		// ==========================================================================
		// offset each contact polyline separately
		// ==========================================================================

		vector<vector<double>> upward_offsets_locals_temp(contact_polyline_.size());// inner vector size = number of points in that polyline
		vector<vector<double>> downward_offsets_locals_temp(contact_polyline_.size());// inner vector size = number of points in that polyline
		vector<vector<bool>> is_upward_collapsed_locals_temp(contact_polyline_.size());// inner vector size = number of points in that polyline
		vector<vector<bool>> is_downward_collapsed_locals_temp(contact_polyline_.size());// inner vector size = number of points in that polyline
		vector<SurfaceMesh> part_contact_meshes(contact_polyline_.size());
		for (int iContact = 0; iContact < contact_polyline_.size(); iContact++)
		{
			// offset this contact polyline
			const ContactPolyline& contact_polyline = contact_polyline_[iContact];

			// gather points 
			vector<bool> edge_parallel_local;// size = 2 * contact_polyline.num_key_ + 1
			const vector<Eigen::Vector3d>& polyline_points = all_polyline_points[iContact];// size = 2 * contact_polyline.num_key_ + 2
			// start point
			edge_parallel_local.push_back(false);// from the start point to the first key point, not parallel to edge
			// key points
			for (int iKey = 0; iKey < contact_polyline.num_key_; iKey++)
			{
				edge_parallel_local.push_back(true);// from key point start to key point end, parallel to edge
				edge_parallel_local.push_back(false);// from key point end to next key point start or to the end, not parallel to edge
			}
			// end point
			const vector<Eigen::Vector3d>& vertex_offset = contact_polyline.vertex_offset_directions_;

			// offset 
			bool is_closed = false;// one polyline is always open
			bool test_intersection = false;
			OffsetPolylines(polyline_points, is_closed, vertex_offset, edge_parallel_local, part_contact_meshes[iContact],
				upward_offsets_locals_temp[iContact], downward_offsets_locals_temp[iContact],
				is_upward_collapsed_locals_temp[iContact], is_downward_collapsed_locals_temp[iContact],
				current_offset_distance[iContact], _render, test_intersection);
		}

		// ==========================================================================
		// for the junction points, make sure the offsets are consistent
		// multiple upward/downward offsets at the junction point should be the same(minimum among them)
		// ==========================================================================
		for (int iJunction = 0; iJunction < junction_points_.size(); iJunction++)
		{
			const JunctionPoint& junction_point = junction_points_[iJunction];
			const vector<int>& involved_contact_indices = junction_point.contact_polyline_indices_;
			const vector<bool>& is_start_point = junction_point.is_start_point_;
			vector<int> point_id(is_start_point.size());
			for (int k = 0; k < is_start_point.size(); k++)
			{
				bool is_start = is_start_point[k];
				if (is_start)
				{
					point_id[k] = 0;
				}
				else
				{
					point_id[k] = all_polyline_points[involved_contact_indices[k]].size() - 1;
				}
			}

			double min_offset_up = std::numeric_limits<double>::max();
			double min_offset_down = std::numeric_limits<double>::max();
			for (int iPolyline = 0; iPolyline < involved_contact_indices.size(); iPolyline++)
			{
				int contact_id = involved_contact_indices[iPolyline];
				int pid = point_id[iPolyline];
				double offset_up = upward_offsets_locals_temp[contact_id][pid];
				double offset_down = downward_offsets_locals_temp[contact_id][pid];
				if (offset_up < min_offset_up)
				{
					min_offset_up = offset_up;
				}
				if (offset_down < min_offset_down)
				{
					min_offset_down = offset_down;
				}
			}
			// update all involved contact polylines to have the min offsets
			for (int iPolyline = 0; iPolyline < involved_contact_indices.size(); iPolyline++)
			{
				int contact_id = involved_contact_indices[iPolyline];
				int pid = point_id[iPolyline];
				if (upward_offsets_locals_temp[contact_id][pid] > min_offset_up)
				{
					upward_offsets_locals_temp[contact_id][pid] = min_offset_up;
					// because the offset is decreased, so it's not collapsed if previously collapsed
					is_upward_collapsed_locals_temp[contact_id][pid] = false;
				}
				if (downward_offsets_locals_temp[contact_id][pid] > min_offset_down)
				{
					downward_offsets_locals_temp[contact_id][pid] = min_offset_down;
					// because the offset is decreased, so it's not collapsed if previously collapsed
					is_downward_collapsed_locals_temp[contact_id][pid] = false;
				}
			}
		}

		// ==========================================================================
		// check square pairwise intersections for all edges in each polyline
		// if two non-adjacent edges have intersecting squares, decrease the offset distance and recompute all offsets
		// ==========================================================================
		// individual offset meshes of each edge; outer vector size = contact_polyline_.size(); 
		// inner vector size = number of edges in that polyline, which is all_polyline_points[iContact].size() - 1
		vector<vector<SurfaceMeshExact>> offset_meshes(contact_polyline_.size());
		for (int iContact = 0; iContact < contact_polyline_.size(); iContact++)
		{
			int edge_num = all_polyline_points[iContact].size() - 1;
			for (int iEdge = 0; iEdge < edge_num; ++iEdge) {
				int edge_start = iEdge;
				int edge_end = iEdge + 1;

				SurfaceMeshExact single_mesh;
				Eigen::Vector3d dir_start = contact_polyline_[iContact].vertex_offset_directions_[edge_start];
				double dir_startn = dir_start.norm();
				Eigen::Vector3d dir_start_normalized = (dir_startn < 1e-10) ? Eigen::Vector3d::Zero() : dir_start.normalized();
				Eigen::Vector3d dir_end = contact_polyline_[iContact].vertex_offset_directions_[edge_end];
				double dir_endn_norm = dir_end.norm();
				Eigen::Vector3d dir_end_normalized = (dir_endn_norm < 1e-10) ? Eigen::Vector3d::Zero() : dir_end.normalized();

				// Upward quad: (oi, oj, up_j, up_i) -> two triangles (oi, oj, up_j) and (oi, up_j, up_i)
				Eigen::Vector3d p_up_i = all_polyline_points[iContact][edge_start] - dir_start_normalized * upward_offsets_locals_temp[iContact][edge_start];
				Eigen::Vector3d p_up_j = all_polyline_points[iContact][edge_end] - dir_end_normalized * upward_offsets_locals_temp[iContact][edge_end];
				auto ui = single_mesh.add_vertex(SurfaceMeshExact::Point(p_up_i[0], p_up_i[1], p_up_i[2]));
				auto uj = single_mesh.add_vertex(SurfaceMeshExact::Point(p_up_j[0], p_up_j[1], p_up_j[2]));
				// Downward quad: (oi, oj, down_j, down_i)
				Eigen::Vector3d p_down_i = all_polyline_points[iContact][edge_start] + dir_start_normalized * downward_offsets_locals_temp[iContact][edge_start];
				Eigen::Vector3d p_down_j = all_polyline_points[iContact][edge_end] + dir_end_normalized * downward_offsets_locals_temp[iContact][edge_end];
				auto di = single_mesh.add_vertex(SurfaceMeshExact::Point(p_down_i[0], p_down_i[1], p_down_i[2]));
				auto dj = single_mesh.add_vertex(SurfaceMeshExact::Point(p_down_j[0], p_down_j[1], p_down_j[2]));
				single_mesh.add_face(di, dj, uj);
				single_mesh.add_face(di, uj, ui);

				offset_meshes[iContact].push_back(single_mesh);

				if (0&&_render != nullptr) {
					int iPoint = edge_start;
					int next = edge_end;
					vector<Eigen::Vector3d> _polyline = all_polyline_points[iContact];
					// render the oi, oj, up_i, up_j, down_i, down_j points and edges for the squares
					_render->AddPoint(Eigen::Vector3d(p_up_i[0], p_up_i[1], p_up_i[2]), Eigen::Vector3d(0, 1, 0));
					_render->AddPoint(Eigen::Vector3d(p_up_j[0], p_up_j[1], p_up_j[2]), Eigen::Vector3d(0, 1, 0));
					_render->AddPoint(Eigen::Vector3d(p_down_i[0], p_down_i[1], p_down_i[2]), Eigen::Vector3d(0, 0, 1));
					_render->AddPoint(Eigen::Vector3d(p_down_j[0], p_down_j[1], p_down_j[2]), Eigen::Vector3d(0, 0, 1));
					_render->AddPoint(Eigen::Vector3d(_polyline[iPoint][0], _polyline[iPoint][1], _polyline[iPoint][2]), Eigen::Vector3d(1, 0, 0));
					_render->AddPoint(Eigen::Vector3d(_polyline[next][0], _polyline[next][1], _polyline[next][2]), Eigen::Vector3d(1, 0, 0));
					// lines connecting oi to up_i and down_i
					_render->AddEdge(Eigen::Vector3d(_polyline[iPoint][0], _polyline[iPoint][1], _polyline[iPoint][2]),
						Eigen::Vector3d(p_up_i[0], p_up_i[1], p_up_i[2]), Eigen::Vector3d(0, 1, 0));
					_render->AddEdge(Eigen::Vector3d(_polyline[iPoint][0], _polyline[iPoint][1], _polyline[iPoint][2]),
						Eigen::Vector3d(p_down_i[0], p_down_i[1], p_down_i[2]), Eigen::Vector3d(0, 0, 1));
					// lines connecting oj to up_j and down_j
					_render->AddEdge(Eigen::Vector3d(_polyline[next][0], _polyline[next][1], _polyline[next][2]),
						Eigen::Vector3d(p_up_j[0], p_up_j[1], p_up_j[2]), Eigen::Vector3d(0, 1, 0));
					_render->AddEdge(Eigen::Vector3d(_polyline[next][0], _polyline[next][1], _polyline[next][2]),
						Eigen::Vector3d(p_down_j[0], p_down_j[1], p_down_j[2]), Eigen::Vector3d(0, 0, 1));
					//lines connecting oi to oj
					_render->AddEdge(Eigen::Vector3d(_polyline[iPoint][0], _polyline[iPoint][1], _polyline[iPoint][2]),
						Eigen::Vector3d(_polyline[next][0], _polyline[next][1], _polyline[next][2]), Eigen::Vector3d(1, 0, 0));

				}
			}

		}

		// within each part, check pairwise intersections
		// avoid testing neighboring meshes sharing an edge
		vector<vector<bool>> has_intersection(contact_polyline_.size());
		bool has_any_intersection = false;
		for (size_t i = 0; i < offset_meshes.size(); ++i) {
			has_intersection[i].resize(offset_meshes[i].size(), false);
		}
		for (int iPart = 0; iPart < part_boundary_.size(); iPart++)
		{
			// construct a index chain that connects all contact polylines for this part 
			const vector<std::pair<int, bool>>& contact_indices = part_boundary_[iPart];
			vector<array<int, 2>> index_chain;// size = num of contact polyline edges of this part; each element: [contact_index, edge_num]
			for (int k = 0; k < contact_indices.size(); k++)
			{
				int contact_id = contact_indices[k].first;
				bool is_follow_polyline_direction = contact_indices[k].second;
				int edge_num = offset_meshes[contact_id].size();
				if (is_follow_polyline_direction)
				{
					for (int e = 0; e < edge_num; e++)
					{
						index_chain.push_back({ contact_id, e });
					}
				}
				else
				{
					for (int e = edge_num - 1; e >= 0; e--)
					{
						index_chain.push_back({ contact_id, e });
					}
				}
			}

			// iterating all offset meshes in this part by index_chain
			// check all the other non-adjacent offset meshes for intersection
			for (size_t i = 0; i < index_chain.size(); ++i) {
				int contact_i = index_chain[i][0];
				int edge_i = index_chain[i][1];
				SurfaceMeshExact& mesh_i = offset_meshes[contact_i][edge_i];
				for (size_t j = i + 2; j < index_chain.size(); ++j) {
					// skip neighboring meshes
					if ((i == 0 && j == index_chain.size() - 1)) {
						continue;
					}
					int contact_j = index_chain[j][0];
					int edge_j = index_chain[j][1];
					SurfaceMeshExact& mesh_j = offset_meshes[contact_j][edge_j];
					bool is_intersect;
					//if ((!CGAL::is_triangle_mesh(mesh_i)) || (!CGAL::is_triangle_mesh(mesh_j))) {
					//	std::cerr << "WARNING ContactModel::OffsetPolylines Mesh is not triangle mesh.\n";
					//	is_intersect = true;
					//}
					//else
					//{
						is_intersect = CGAL::Polygon_mesh_processing::do_intersect(mesh_i, mesh_j);
					//}
					if (is_intersect)
					{
						has_intersection[contact_i][edge_i] = true;
						has_intersection[contact_j][edge_j] = true;
						has_any_intersection = true;

						// render the intersecting meshes for debugging
						if (_render != nullptr && 0)
						{
							//add mesh edges of mesh_i
							for (auto e_it = mesh_i.edges_begin(); e_it != mesh_i.edges_end(); ++e_it) {
								auto heh = mesh_i.halfedge(*e_it);
								auto from_vh = mesh_i.source(heh);
								auto to_vh = mesh_i.target(heh);
								auto p_from = mesh_i.point(from_vh);
								auto p_to = mesh_i.point(to_vh);
								_render->AddEdge(Eigen::Vector3d(p_from[0], p_from[1], p_from[2]),
									Eigen::Vector3d(p_to[0], p_to[1], p_to[2]), Eigen::Vector3d(1, 0, 1));
							}
							// add mesh edges of mesh_j
							for (auto e_it = mesh_j.edges_begin(); e_it != mesh_j.edges_end(); ++e_it) {
								auto heh = mesh_j.halfedge(*e_it);
								auto from_vh = mesh_j.source(heh);
								auto to_vh = mesh_j.target(heh);
								auto p_from = mesh_j.point(from_vh);
								auto p_to = mesh_j.point(to_vh);
								_render->AddEdge(Eigen::Vector3d(p_from[0], p_from[1], p_from[2]),
									Eigen::Vector3d(p_to[0], p_to[1], p_to[2]), Eigen::Vector3d(1, 1, 0));
							}
						}
					}
				}
			}
		}
		
		// another shrink check: 
		// for each end edge of polylines: denote e:(p,q), where p is the second/second last point, and q is the first/last point
		// check if the downward offset line segment of p: line_seg(p): (p, p + d_p) 
		// intersects with the downward offset ray of q: ray(q): q + x* d_q, x in [0, +infinity]
		// if intersects, then need to shrink the offset distances at p
		// or if the distance of the point p_down to the line segment of q (q, plane center) is less than a threshold, then also need to shrink the offset distances at p
		bool need_shrink_end_points = false;
		vector<array<bool, 2>> shrink_end_points(contact_polyline_.size(), array<bool, 2>{false, false});// arry is polyline (first edge, last edge)
		for (int iContact = 0; iContact < contact_polyline_.size(); iContact++)
		{
			int edge_num = all_polyline_points[iContact].size() - 1;
			if (edge_num > 1)
			{
				array<bool, 2> shrink_flags = { false, false };// polyline first edge, last edge
				vector<array<int, 2>> edge_indices = { array<int, 2>{1, 0}, array<int, 2>{edge_num - 1, edge_num} };// point index of the edge; keep the endpoint of the edge at the back of the index
				for (int iEdge = 0; iEdge < edge_indices.size(); ++iEdge) {
					int p = edge_indices[iEdge][0];// second last point
					int q = edge_indices[iEdge][1];// last point

					Eigen::Vector3d dir_p = contact_polyline_[iContact].vertex_offset_directions_[p];
					double dir_pn = dir_p.norm();
					Eigen::Vector3d dir_p_normalized = (dir_pn < 1e-10) ? Eigen::Vector3d::Zero() : dir_p.normalized();
					Eigen::Vector3d dir_q = contact_polyline_[iContact].vertex_offset_directions_[q];
					double dir_qn_norm = dir_q.norm();
					Eigen::Vector3d dir_q_normalized = (dir_qn_norm < 1e-10) ? Eigen::Vector3d::Zero() : dir_q.normalized();
					Eigen::Vector3d p_down = all_polyline_points[iContact][p] + dir_p_normalized * downward_offsets_locals_temp[iContact][p];
					//Eigen::Vector3d q_down = all_polyline_points[iContact][q] + dir_q_normalized * downward_offsets_locals_temp[iContact][q];

					double distance_p_to_qlineseg = DistancePointToLineSegment(p_down,
						all_polyline_points[iContact][q], plane_center_);
					if (distance_p_to_qlineseg < _thin_edge_threshold)
					{
						shrink_flags[iEdge] = true;
						need_shrink_end_points = true;
						//cout << "ContactModel::BuildPartContacts: need shrink at contact polyline " << iContact
						//	<< " edge " << iEdge << " due to thin edge distance check: distance_p_to_qlineseg = "
						//	<< distance_p_to_qlineseg << endl;
						//_render->AddPoint(p_down, Eigen::Vector3d(1, 0, 0));
						//_render->AddEdge(all_polyline_points[iContact][q], plane_center_, Eigen::Vector3d(1,1, 0));

						continue;
					}

					const Eigen::Vector3d& ray_dir = dir_q_normalized;
					const Eigen::Vector3d& ray_origin = all_polyline_points[iContact][q];
					const Eigen::Vector3d& seg_start = all_polyline_points[iContact][p];
					const Eigen::Vector3d& seg_end = p_down;
					double intersection_t;//not used
					bool is_intersect = RaySegmentIntersection(ray_origin, ray_dir, seg_start, seg_end, intersection_t);

					if (is_intersect)
					{
						shrink_flags[iEdge] = true;
						need_shrink_end_points = true;
					}
					



				}
				shrink_end_points[iContact] = shrink_flags;
			}

		}

		// yet another check: if an end edge is too thin, then shrink the second/second last point offset


		// ==========================================================================
		// update successful one to the output
		// ==========================================================================
		if (!has_any_intersection && !need_shrink_end_points)
		{
			success = true;
			upward_offsets_locals = upward_offsets_locals_temp;
			downward_offsets_locals = downward_offsets_locals_temp;
			is_upward_collapsed_locals = is_upward_collapsed_locals_temp;
			is_downward_collapsed_locals = is_downward_collapsed_locals_temp;
			_part_contacts = part_contact_meshes;

			bool all_maxed_out = true;
			for (int iContact = 0; iContact < contact_polyline_.size(); iContact++)
			{
				int num_points = all_polyline_points[iContact].size();
				for (int iPoint = 0; iPoint < num_points; iPoint++)
				{
					if (current_offset_distance[iContact][iPoint] < max_offset - 1e-6)
					{
						all_maxed_out = false;
						break;
					}
				}
			}
			if (all_maxed_out)
			{
				break;
			}
		}

		// ==========================================================================
		// update offset distance bounds based on intersection results
		// ==========================================================================

		if (iIter == max_iter - 1)
		{
			if (success == false)
			{
				// last iteration, cannot resolve intersections, save the current one for visualization
				_part_contacts = part_contact_meshes;

				//success = true;
				//upward_offsets_locals = upward_offsets_locals_temp;
				//downward_offsets_locals = downward_offsets_locals_temp;
				//is_upward_collapsed_locals = is_upward_collapsed_locals_temp;
				//is_downward_collapsed_locals = is_downward_collapsed_locals_temp;
				//_part_contacts = part_contact_meshes;

				// render intersection of the last iteration for debugging
				if (_render != nullptr && 1)
				{
					cout << "DEBUGGGGGGGGGGGGGGG ContactModel::BuildPartContacts: final iteration with intersections, rendering intersecting meshes." << endl;
					for (int iPart = 0; iPart < part_boundary_.size(); iPart++)
					{
						// construct a index chain that connects all contact polylines for this part 
						const vector<std::pair<int, bool>>& contact_indices = part_boundary_[iPart];
						vector<array<int, 2>> index_chain;// size = num of contact polyline edges of this part; each element: [contact_index, edge_num]
						for (int k = 0; k < contact_indices.size(); k++)
						{
							int contact_id = contact_indices[k].first;
							bool is_follow_polyline_direction = contact_indices[k].second;
							int edge_num = offset_meshes[contact_id].size();
							if (is_follow_polyline_direction)
							{
								for (int e = 0; e < edge_num; e++)
								{
									index_chain.push_back({ contact_id, e });
								}
							}
							else
							{
								for (int e = edge_num - 1; e >= 0; e--)
								{
									index_chain.push_back({ contact_id, e });
								}
							}
						}

						// iterating all offset meshes in this part by index_chain
						// check all the other non-adjacent offset meshes for intersection
						for (size_t i = 0; i < index_chain.size(); ++i) {
							int contact_i = index_chain[i][0];
							int edge_i = index_chain[i][1];
							SurfaceMeshExact& mesh_i = offset_meshes[contact_i][edge_i];
							for (size_t j = i + 2; j < index_chain.size(); ++j) {
								// skip neighboring meshes
								if ((i == 0 && j == index_chain.size() - 1)) {
									continue;
								}
								int contact_j = index_chain[j][0];
								int edge_j = index_chain[j][1];
								SurfaceMeshExact& mesh_j = offset_meshes[contact_j][edge_j];
								bool is_intersect;
								//if ((!CGAL::is_triangle_mesh(mesh_i)) || (!CGAL::is_triangle_mesh(mesh_j))) {
								//	std::cerr << "WARNING ContactModel::OffsetPolylines Mesh is not triangle mesh.\n";
								//	is_intersect = true;
								//}
								//else
								//{
								is_intersect = CGAL::Polygon_mesh_processing::do_intersect(mesh_i, mesh_j);
								//}
								if (is_intersect)
								{
									has_intersection[contact_i][edge_i] = true;
									has_intersection[contact_j][edge_j] = true;
									has_any_intersection = true;

									//cout << "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!ContactModel::BuildPartContacts: final iteration intersection between contact polyline "
									//	<< contact_i << " edge " << edge_i << " and contact polyline "
									//	<< contact_j << " edge " << edge_j << endl;

									// render the intersecting meshes for debugging
									//add mesh edges of mesh_i
									for (auto e_it = mesh_i.edges_begin(); e_it != mesh_i.edges_end(); ++e_it) {
										auto heh = mesh_i.halfedge(*e_it);
										auto from_vh = mesh_i.source(heh);
										auto to_vh = mesh_i.target(heh);
										auto p_from = mesh_i.point(from_vh);
										auto p_to = mesh_i.point(to_vh);
										_render->AddEdge(Eigen::Vector3d(p_from[0], p_from[1], p_from[2]),
											Eigen::Vector3d(p_to[0], p_to[1], p_to[2]), Eigen::Vector3d(1, 0, 1));
									}
									// add mesh edges of mesh_j
									for (auto e_it = mesh_j.edges_begin(); e_it != mesh_j.edges_end(); ++e_it) {
										auto heh = mesh_j.halfedge(*e_it);
										auto from_vh = mesh_j.source(heh);
										auto to_vh = mesh_j.target(heh);
										auto p_from = mesh_j.point(from_vh);
										auto p_to = mesh_j.point(to_vh);
										_render->AddEdge(Eigen::Vector3d(p_from[0], p_from[1], p_from[2]),
											Eigen::Vector3d(p_to[0], p_to[1], p_to[2]), Eigen::Vector3d(1, 1, 0));
									}
								
								}
								else
								{
									//cout << "ContactModel::BuildPartContacts: final iteration NO intersection between contact polyline "
									//	<< contact_i << " edge " << edge_i << " and contact polyline "
									//	<< contact_j << " edge " << edge_j << endl;
								}
							}
						}
					}

					for (int iContact = 0; iContact < contact_polyline_.size(); iContact++)
					{
						int edge_num = all_polyline_points[iContact].size() - 1;
						if (edge_num > 1)
						{
							array<bool, 2> shrink_flags = { false, false };// polyline first edge, last edge
							vector<array<int, 2>> edge_indices = { array<int, 2>{1, 0}, array<int, 2>{edge_num - 1, edge_num} };// point index of the edge; keep the endpoint of the edge at the back of the index
							for (int iEdge = 0; iEdge < edge_indices.size(); ++iEdge) {
								int p = edge_indices[iEdge][0];// second last point
								int q = edge_indices[iEdge][1];// last point

								Eigen::Vector3d dir_p = contact_polyline_[iContact].vertex_offset_directions_[p];
								double dir_pn = dir_p.norm();
								Eigen::Vector3d dir_p_normalized = (dir_pn < 1e-10) ? Eigen::Vector3d::Zero() : dir_p.normalized();
								Eigen::Vector3d dir_q = contact_polyline_[iContact].vertex_offset_directions_[q];
								double dir_qn_norm = dir_q.norm();
								Eigen::Vector3d dir_q_normalized = (dir_qn_norm < 1e-10) ? Eigen::Vector3d::Zero() : dir_q.normalized();
								Eigen::Vector3d p_down = all_polyline_points[iContact][p] + dir_p_normalized * downward_offsets_locals_temp[iContact][p];
								//Eigen::Vector3d q_down = all_polyline_points[iContact][q] + dir_q_normalized * downward_offsets_locals_temp[iContact][q];

								double distance_p_to_qlineseg = DistancePointToLineSegment(p_down,
									all_polyline_points[iContact][q], plane_center_);
								if (distance_p_to_qlineseg < _thin_edge_threshold)
								{
									shrink_flags[iEdge] = true;
									need_shrink_end_points = true;
									cout << "ContactModel::BuildPartContacts: need shrink at contact polyline " << iContact
										<< " edge " << iEdge << " due to thin edge distance check: distance_p_to_qlineseg = "
										<< distance_p_to_qlineseg << endl;
									_render->AddPoint(p_down, Eigen::Vector3d(1, 0, 0));
									_render->AddEdge(all_polyline_points[iContact][q], plane_center_, Eigen::Vector3d(1,1, 0));

									continue;
								}

								const Eigen::Vector3d& ray_dir = dir_q_normalized;
								const Eigen::Vector3d& ray_origin = all_polyline_points[iContact][q];
								const Eigen::Vector3d& seg_start = all_polyline_points[iContact][p];
								const Eigen::Vector3d& seg_end = p_down;
								double intersection_t;//not used
								bool is_intersect = RaySegmentIntersection(ray_origin, ray_dir, seg_start, seg_end, intersection_t);

								if (is_intersect)
								{
									shrink_flags[iEdge] = true;
									need_shrink_end_points = true;

									// render the intersecting geometry for debugging
									// segment
									_render->AddEdge(seg_start, seg_end, Eigen::Vector3d(1, 0, 0));
									// ray
									_render->AddEdge(all_polyline_points[iContact][q], plane_center_, Eigen::Vector3d(1, 1, 0));

								}




							}
							shrink_end_points[iContact] = shrink_flags;
						}

					}

				}
			}

			// last iteration, no need to update
			break;
		}
		// From vector<vector<bool>> has_intersection, update is_shrink_needed (vertex level; inner vector size = polyline point number)
		// one vertex may be shared by two or more edges; if any of the edges has intersection, then this vertex needs to shrink
		vector<vector<bool>> is_shrink_needed(contact_polyline_.size());
		for (int iContact = 0; iContact < contact_polyline_.size(); iContact++)
		{
			int num_points = all_polyline_points[iContact].size();
			is_shrink_needed[iContact].resize(num_points, false);
			int edge_num = num_points - 1;
			for (int iEdge = 0; iEdge < edge_num; iEdge++)
			{
				if (has_intersection[iContact][iEdge])
				{
					// mark the two vertices of this edge as needing shrink
					is_shrink_needed[iContact][iEdge] = true;
					is_shrink_needed[iContact][iEdge + 1] = true;
				}
			}
			if (shrink_end_points[iContact][0])
			{
				// first edge needs shrink at second point
				is_shrink_needed[iContact][1] = true;
				if (is_shrink_needed[iContact].size() >= 3)
				{
					// this is the key line, also need to shrink the third point
					is_shrink_needed[iContact][2] = true;
				}
			}

			if (shrink_end_points[iContact][1])
			{
				// last edge needs shrink at second last point
				is_shrink_needed[iContact][num_points - 2] = true;
				if (is_shrink_needed[iContact].size() >= 3)
				{
					// this is the key line, also need to shrink the third last point
					is_shrink_needed[iContact][num_points - 3] = true;
				}
			}

		}
		// update the offset distance bounds and current offset distance
		for (int iContact = 0; iContact < contact_polyline_.size(); iContact++)
		{
			bool is_uniform_shrink_for_each_polyline = true;

			if (!is_uniform_shrink_for_each_polyline)
			{
				int num_points = all_polyline_points[iContact].size();
				for (int iPoint = 0; iPoint < num_points; iPoint++)
				{
					if (is_shrink_needed[iContact][iPoint])
					{
						// need to shrink offset distance
						offset_upper_bound[iContact][iPoint] = current_offset_distance[iContact][iPoint];
					}
					else
					{
						// no need to shrink offset distance
						offset_lower_bound[iContact][iPoint] = current_offset_distance[iContact][iPoint];
					}
					current_offset_distance[iContact][iPoint] = 0.5 * (offset_lower_bound[iContact][iPoint] + offset_upper_bound[iContact][iPoint]);
				}
			}
			else
			{
				// uniform shrink for all points in this polyline
				bool need_shrink_this_polyline = false;
				int num_points = all_polyline_points[iContact].size();
				for (int iPoint = 0; iPoint < num_points; iPoint++)
				{
					if (is_shrink_needed[iContact][iPoint])
					{
						need_shrink_this_polyline = true;
						break;
					}
				}
				if (need_shrink_this_polyline)
				{
					// shrink all points
					for (int iPoint = 0; iPoint < num_points; iPoint++)
					{
						offset_upper_bound[iContact][iPoint] = current_offset_distance[iContact][iPoint];
					}
				}
				else
				{
					for (int iPoint = 0; iPoint < num_points; iPoint++)
					{
						offset_lower_bound[iContact][iPoint] = current_offset_distance[iContact][iPoint];
					}
				}
				for (int iPoint = 0; iPoint < num_points; iPoint++)
				{
					current_offset_distance[iContact][iPoint] = 0.5 * (offset_lower_bound[iContact][iPoint] + offset_upper_bound[iContact][iPoint]);
				}
			}
		}
	}

	// ==========================================================================
	// if not success iteratively shrink the key contact lengths
	// ==========================================================================
	if (!success && 1)
	{
		int max_length_iter = 10;
		if (part_graph_->GetPartNum() > 6)
		{
			max_length_iter = 50;
		}
		vector<vector<double>> current_key_length(contact_polyline_.size());// inner vector size = number of key contacts
		vector<vector<double>> key_length_max_bound(contact_polyline_.size());
		vector<vector<double>> key_length_lower_bound(contact_polyline_.size());
		vector<vector<double>> key_length_upper_bound(contact_polyline_.size());
		for (int iContact = 0; iContact < contact_polyline_.size(); iContact++)
		{
			int key_num = contact_polyline_[iContact].num_key_;
			current_key_length[iContact].resize(key_num);
			key_length_lower_bound[iContact].resize(key_num, 0.001);
			key_length_upper_bound[iContact].resize(key_num);
			key_length_max_bound[iContact].resize(key_num);
			for (int iKey = 0; iKey < key_num; iKey++)
			{
				current_key_length[iContact][iKey] = contact_polyline_[iContact].key_contacts_[iKey].l_forward_ + contact_polyline_[iContact].key_contacts_[iKey].l_back_;
				key_length_upper_bound[iContact][iKey] = current_key_length[iContact][iKey];
				key_length_max_bound[iContact][iKey] = current_key_length[iContact][iKey];
			}
		}
		for (int iIter = 0; iIter < max_length_iter; iIter++)
		{
			all_polyline_points.clear();
			all_polyline_points.resize(contact_polyline_.size());
			for (int iContact = 0; iContact < contact_polyline_.size(); iContact++)
			{
				const ContactPolyline& contact_polyline = contact_polyline_[iContact];
				// gather points 
				vector<Eigen::Vector3d>& polyline_points = all_polyline_points[iContact];// size = 2 * contact_polyline.num_key_ + 2
				// start point
				polyline_points.push_back(*contact_polyline.start_position_);
				// key points
				for (int iKey = 0; iKey < contact_polyline.num_key_; iKey++)
				{
					polyline_points.push_back(contact_polyline.key_lines_[iKey][0]);
					polyline_points.push_back(contact_polyline.key_lines_[iKey][1]);
				}
				// end point
				polyline_points.push_back(*contact_polyline.end_position_);
			}

			// ==========================================================================
			// offset each contact polyline separately
			// ==========================================================================

			vector<vector<double>> upward_offsets_locals_temp(contact_polyline_.size());// inner vector size = number of points in that polyline
			vector<vector<double>> downward_offsets_locals_temp(contact_polyline_.size());// inner vector size = number of points in that polyline
			vector<vector<bool>> is_upward_collapsed_locals_temp(contact_polyline_.size());// inner vector size = number of points in that polyline
			vector<vector<bool>> is_downward_collapsed_locals_temp(contact_polyline_.size());// inner vector size = number of points in that polyline
			vector<SurfaceMesh> part_contact_meshes(contact_polyline_.size());
			for (int iContact = 0; iContact < contact_polyline_.size(); iContact++)
			{
				// offset this contact polyline
				const ContactPolyline& contact_polyline = contact_polyline_[iContact];

				// gather points 
				vector<bool> edge_parallel_local;// size = 2 * contact_polyline.num_key_ + 1
				const vector<Eigen::Vector3d>& polyline_points = all_polyline_points[iContact];// size = 2 * contact_polyline.num_key_ + 2
				// start point
				edge_parallel_local.push_back(false);// from the start point to the first key point, not parallel to edge
				// key points
				for (int iKey = 0; iKey < contact_polyline.num_key_; iKey++)
				{
					edge_parallel_local.push_back(true);// from key point start to key point end, parallel to edge
					edge_parallel_local.push_back(false);// from key point end to next key point start or to the end, not parallel to edge
				}
				// end point
				const vector<Eigen::Vector3d>& vertex_offset = contact_polyline.vertex_offset_directions_;

				// offset 
				bool is_closed = false;// one polyline is always open
				bool test_intersection = false;
				OffsetPolylines(polyline_points, is_closed, vertex_offset, edge_parallel_local, part_contact_meshes[iContact],
					upward_offsets_locals_temp[iContact], downward_offsets_locals_temp[iContact],
					is_upward_collapsed_locals_temp[iContact], is_downward_collapsed_locals_temp[iContact],
					current_offset_distance[iContact], _render, test_intersection);
			}

			// ==========================================================================
			// for the junction points, make sure the offsets are consistent
			// multiple upward/downward offsets at the junction point should be the same(minimum among them)
			// ==========================================================================
			for (int iJunction = 0; iJunction < junction_points_.size(); iJunction++)
			{
				const JunctionPoint& junction_point = junction_points_[iJunction];
				const vector<int>& involved_contact_indices = junction_point.contact_polyline_indices_;
				const vector<bool>& is_start_point = junction_point.is_start_point_;
				vector<int> point_id(is_start_point.size());
				for (int k = 0; k < is_start_point.size(); k++)
				{
					bool is_start = is_start_point[k];
					if (is_start)
					{
						point_id[k] = 0;
					}
					else
					{
						point_id[k] = all_polyline_points[involved_contact_indices[k]].size() - 1;
					}
				}

				double min_offset_up = std::numeric_limits<double>::max();
				double min_offset_down = std::numeric_limits<double>::max();
				for (int iPolyline = 0; iPolyline < involved_contact_indices.size(); iPolyline++)
				{
					int contact_id = involved_contact_indices[iPolyline];
					int pid = point_id[iPolyline];
					double offset_up = upward_offsets_locals_temp[contact_id][pid];
					double offset_down = downward_offsets_locals_temp[contact_id][pid];
					if (offset_up < min_offset_up)
					{
						min_offset_up = offset_up;
					}
					if (offset_down < min_offset_down)
					{
						min_offset_down = offset_down;
					}
				}
				// update all involved contact polylines to have the min offsets
				for (int iPolyline = 0; iPolyline < involved_contact_indices.size(); iPolyline++)
				{
					int contact_id = involved_contact_indices[iPolyline];
					int pid = point_id[iPolyline];
					if (upward_offsets_locals_temp[contact_id][pid] > min_offset_up)
					{
						upward_offsets_locals_temp[contact_id][pid] = min_offset_up;
						// because the offset is decreased, so it's not collapsed if previously collapsed
						is_upward_collapsed_locals_temp[contact_id][pid] = false;
					}
					if (downward_offsets_locals_temp[contact_id][pid] > min_offset_down)
					{
						downward_offsets_locals_temp[contact_id][pid] = min_offset_down;
						// because the offset is decreased, so it's not collapsed if previously collapsed
						is_downward_collapsed_locals_temp[contact_id][pid] = false;
					}
				}
			}

			// ==========================================================================
			// check square pairwise intersections for all edges in each polyline
			// if two non-adjacent edges have intersecting squares, decrease the offset distance and recompute all offsets
			// ==========================================================================
			// individual offset meshes of each edge; outer vector size = contact_polyline_.size(); 
			// inner vector size = number of edges in that polyline, which is all_polyline_points[iContact].size() - 1
			vector<vector<SurfaceMeshExact>> offset_meshes(contact_polyline_.size());
			for (int iContact = 0; iContact < contact_polyline_.size(); iContact++)
			{
				int edge_num = all_polyline_points[iContact].size() - 1;
				for (int iEdge = 0; iEdge < edge_num; ++iEdge) {
					int edge_start = iEdge;
					int edge_end = iEdge + 1;

					SurfaceMeshExact single_mesh;
					Eigen::Vector3d dir_start = contact_polyline_[iContact].vertex_offset_directions_[edge_start];
					double dir_startn = dir_start.norm();
					Eigen::Vector3d dir_start_normalized = (dir_startn < 1e-10) ? Eigen::Vector3d::Zero() : dir_start.normalized();
					Eigen::Vector3d dir_end = contact_polyline_[iContact].vertex_offset_directions_[edge_end];
					double dir_endn_norm = dir_end.norm();
					Eigen::Vector3d dir_end_normalized = (dir_endn_norm < 1e-10) ? Eigen::Vector3d::Zero() : dir_end.normalized();

					// Upward quad: (oi, oj, up_j, up_i) -> two triangles (oi, oj, up_j) and (oi, up_j, up_i)
					Eigen::Vector3d p_up_i = all_polyline_points[iContact][edge_start] - dir_start_normalized * upward_offsets_locals_temp[iContact][edge_start];
					Eigen::Vector3d p_up_j = all_polyline_points[iContact][edge_end] - dir_end_normalized * upward_offsets_locals_temp[iContact][edge_end];
					auto ui = single_mesh.add_vertex(SurfaceMeshExact::Point(p_up_i[0], p_up_i[1], p_up_i[2]));
					auto uj = single_mesh.add_vertex(SurfaceMeshExact::Point(p_up_j[0], p_up_j[1], p_up_j[2]));
					// Downward quad: (oi, oj, down_j, down_i)
					Eigen::Vector3d p_down_i = all_polyline_points[iContact][edge_start] + dir_start_normalized * downward_offsets_locals_temp[iContact][edge_start];
					Eigen::Vector3d p_down_j = all_polyline_points[iContact][edge_end] + dir_end_normalized * downward_offsets_locals_temp[iContact][edge_end];
					auto di = single_mesh.add_vertex(SurfaceMeshExact::Point(p_down_i[0], p_down_i[1], p_down_i[2]));
					auto dj = single_mesh.add_vertex(SurfaceMeshExact::Point(p_down_j[0], p_down_j[1], p_down_j[2]));
					single_mesh.add_face(di, dj, uj);
					single_mesh.add_face(di, uj, ui);

					offset_meshes[iContact].push_back(single_mesh);

					if (0 && _render != nullptr) {
						int iPoint = edge_start;
						int next = edge_end;
						vector<Eigen::Vector3d> _polyline = all_polyline_points[iContact];
						// render the oi, oj, up_i, up_j, down_i, down_j points and edges for the squares
						_render->AddPoint(Eigen::Vector3d(p_up_i[0], p_up_i[1], p_up_i[2]), Eigen::Vector3d(0, 1, 0));
						_render->AddPoint(Eigen::Vector3d(p_up_j[0], p_up_j[1], p_up_j[2]), Eigen::Vector3d(0, 1, 0));
						_render->AddPoint(Eigen::Vector3d(p_down_i[0], p_down_i[1], p_down_i[2]), Eigen::Vector3d(0, 0, 1));
						_render->AddPoint(Eigen::Vector3d(p_down_j[0], p_down_j[1], p_down_j[2]), Eigen::Vector3d(0, 0, 1));
						_render->AddPoint(Eigen::Vector3d(_polyline[iPoint][0], _polyline[iPoint][1], _polyline[iPoint][2]), Eigen::Vector3d(1, 0, 0));
						_render->AddPoint(Eigen::Vector3d(_polyline[next][0], _polyline[next][1], _polyline[next][2]), Eigen::Vector3d(1, 0, 0));
						// lines connecting oi to up_i and down_i
						_render->AddEdge(Eigen::Vector3d(_polyline[iPoint][0], _polyline[iPoint][1], _polyline[iPoint][2]),
							Eigen::Vector3d(p_up_i[0], p_up_i[1], p_up_i[2]), Eigen::Vector3d(0, 1, 0));
						_render->AddEdge(Eigen::Vector3d(_polyline[iPoint][0], _polyline[iPoint][1], _polyline[iPoint][2]),
							Eigen::Vector3d(p_down_i[0], p_down_i[1], p_down_i[2]), Eigen::Vector3d(0, 0, 1));
						// lines connecting oj to up_j and down_j
						_render->AddEdge(Eigen::Vector3d(_polyline[next][0], _polyline[next][1], _polyline[next][2]),
							Eigen::Vector3d(p_up_j[0], p_up_j[1], p_up_j[2]), Eigen::Vector3d(0, 1, 0));
						_render->AddEdge(Eigen::Vector3d(_polyline[next][0], _polyline[next][1], _polyline[next][2]),
							Eigen::Vector3d(p_down_j[0], p_down_j[1], p_down_j[2]), Eigen::Vector3d(0, 0, 1));
						//lines connecting oi to oj
						_render->AddEdge(Eigen::Vector3d(_polyline[iPoint][0], _polyline[iPoint][1], _polyline[iPoint][2]),
							Eigen::Vector3d(_polyline[next][0], _polyline[next][1], _polyline[next][2]), Eigen::Vector3d(1, 0, 0));

					}
				}

			}

			// within each part, check pairwise intersections
			// avoid testing neighboring meshes sharing an edge
			vector<vector<bool>> has_intersection(contact_polyline_.size());
			bool has_any_intersection = false;
			for (size_t i = 0; i < offset_meshes.size(); ++i) {
				has_intersection[i].resize(offset_meshes[i].size(), false);
			}
			for (int iPart = 0; iPart < part_boundary_.size(); iPart++)
			{
				// construct a index chain that connects all contact polylines for this part 
				const vector<std::pair<int, bool>>& contact_indices = part_boundary_[iPart];
				vector<array<int, 2>> index_chain;// size = num of contact polyline edges of this part; each element: [contact_index, edge_num]
				for (int k = 0; k < contact_indices.size(); k++)
				{
					int contact_id = contact_indices[k].first;
					bool is_follow_polyline_direction = contact_indices[k].second;
					int edge_num = offset_meshes[contact_id].size();
					if (is_follow_polyline_direction)
					{
						for (int e = 0; e < edge_num; e++)
						{
							index_chain.push_back({ contact_id, e });
						}
					}
					else
					{
						for (int e = edge_num - 1; e >= 0; e--)
						{
							index_chain.push_back({ contact_id, e });
						}
					}
				}

				// iterating all offset meshes in this part by index_chain
				// check all the other non-adjacent offset meshes for intersection
				for (size_t i = 0; i < index_chain.size(); ++i) {
					int contact_i = index_chain[i][0];
					int edge_i = index_chain[i][1];
					SurfaceMeshExact& mesh_i = offset_meshes[contact_i][edge_i];
					for (size_t j = i + 2; j < index_chain.size(); ++j) {
						// skip neighboring meshes
						if ((i == 0 && j == index_chain.size() - 1)) {
							continue;
						}
						int contact_j = index_chain[j][0];
						int edge_j = index_chain[j][1];
						SurfaceMeshExact& mesh_j = offset_meshes[contact_j][edge_j];
						bool is_intersect;
						//if ((!CGAL::is_triangle_mesh(mesh_i)) || (!CGAL::is_triangle_mesh(mesh_j))) {
						//	std::cerr << "WARNING ContactModel::OffsetPolylines Mesh is not triangle mesh.\n";
						//	is_intersect = true;
						//}
						//else
						//{
						is_intersect = CGAL::Polygon_mesh_processing::do_intersect(mesh_i, mesh_j);
						//}
						if (is_intersect)
						{
							has_intersection[contact_i][edge_i] = true;
							has_intersection[contact_j][edge_j] = true;
							has_any_intersection = true;

							// render the intersecting meshes for debugging
							if (_render != nullptr && 0)
							{
								//add mesh edges of mesh_i
								for (auto e_it = mesh_i.edges_begin(); e_it != mesh_i.edges_end(); ++e_it) {
									auto heh = mesh_i.halfedge(*e_it);
									auto from_vh = mesh_i.source(heh);
									auto to_vh = mesh_i.target(heh);
									auto p_from = mesh_i.point(from_vh);
									auto p_to = mesh_i.point(to_vh);
									_render->AddEdge(Eigen::Vector3d(p_from[0], p_from[1], p_from[2]),
										Eigen::Vector3d(p_to[0], p_to[1], p_to[2]), Eigen::Vector3d(1, 0, 1));
								}
								// add mesh edges of mesh_j
								for (auto e_it = mesh_j.edges_begin(); e_it != mesh_j.edges_end(); ++e_it) {
									auto heh = mesh_j.halfedge(*e_it);
									auto from_vh = mesh_j.source(heh);
									auto to_vh = mesh_j.target(heh);
									auto p_from = mesh_j.point(from_vh);
									auto p_to = mesh_j.point(to_vh);
									_render->AddEdge(Eigen::Vector3d(p_from[0], p_from[1], p_from[2]),
										Eigen::Vector3d(p_to[0], p_to[1], p_to[2]), Eigen::Vector3d(1, 1, 0));
								}
							}
						}
					}
				}
			}

			bool has_any_key_intersection = false;
			vector<vector<bool>> key_has_intersection(contact_polyline_.size());// inner vector size = number of key contacts
			// the key edge is the odd edge in all edges of the polyline, i.e., edge index 1,3,5,...
			// so if has_intersection at an odd edge, then the corresponding key contact has intersection
			for (int iContact = 0; iContact < contact_polyline_.size(); iContact++)
			{
				int key_num = contact_polyline_[iContact].num_key_;
				key_has_intersection[iContact].resize(key_num, false);
				for (int iKey = 0; iKey < key_num; iKey++)
				{
					int edge_index = 2 * iKey + 1;
					if (has_intersection[iContact].size() <= edge_index)
					{
						cout << "ERROR@!!!!!!!!!!!!!!!!!!!!!!! ContactModel::BuildPartContacts: error edge index for key contact intersection check." << endl;
					}
					if (has_intersection[iContact][edge_index])
					{
						key_has_intersection[iContact][iKey] = true;
						has_any_key_intersection = true;
					}
				}
			}

			if (!has_any_key_intersection)
			{
				// success
				success = true;
				// copy the temp results to final results
				upward_offsets_locals = upward_offsets_locals_temp;
				downward_offsets_locals = downward_offsets_locals_temp;
				is_upward_collapsed_locals = is_upward_collapsed_locals_temp;
				is_downward_collapsed_locals = is_downward_collapsed_locals_temp;
				_part_contacts = part_contact_meshes;

				bool all_maxed_out = true;
				for (int iContact = 0; iContact < contact_polyline_.size(); iContact++)
				{
					int num_key = contact_polyline_[iContact].num_key_;
					for (int iKey = 0; iKey < num_key; iKey++)
					{
						if (current_key_length[iContact][iKey] < key_length_max_bound[iContact][iKey] - 1e-6)
						{
							all_maxed_out = false;
							break;
						}
					}
				}
				if (all_maxed_out)
				{
					break;
				}
			}
			
			// ==========================================================================
			// update offset distance bounds based on intersection results
			// ==========================================================================

			if (iIter == max_length_iter - 1)
			{
				if (success == false)
				{
					// last iteration, cannot resolve intersections, save the current one for visualization
					_part_contacts = part_contact_meshes;

					// render intersection of the last iteration for debugging
					if (_render != nullptr && 1)
					{
						cout << "DEBUGGGGGGGGGGGGGGG ContactModel::BuildPartContacts: contact length final iteration with intersections, rendering intersecting meshes." << endl;
						for (int iPart = 0; iPart < part_boundary_.size(); iPart++)
						{
							// construct a index chain that connects all contact polylines for this part 
							const vector<std::pair<int, bool>>& contact_indices = part_boundary_[iPart];
							vector<array<int, 2>> index_chain;// size = num of contact polyline edges of this part; each element: [contact_index, edge_num]
							for (int k = 0; k < contact_indices.size(); k++)
							{
								int contact_id = contact_indices[k].first;
								bool is_follow_polyline_direction = contact_indices[k].second;
								int edge_num = offset_meshes[contact_id].size();
								if (is_follow_polyline_direction)
								{
									for (int e = 0; e < edge_num; e++)
									{
										index_chain.push_back({ contact_id, e });
									}
								}
								else
								{
									for (int e = edge_num - 1; e >= 0; e--)
									{
										index_chain.push_back({ contact_id, e });
									}
								}
							}

							// iterating all offset meshes in this part by index_chain
							// check all the other non-adjacent offset meshes for intersection
							for (size_t i = 0; i < index_chain.size(); ++i) {
								int contact_i = index_chain[i][0];
								int edge_i = index_chain[i][1];
								SurfaceMeshExact& mesh_i = offset_meshes[contact_i][edge_i];
								for (size_t j = i + 2; j < index_chain.size(); ++j) {
									// skip neighboring meshes
									if ((i == 0 && j == index_chain.size() - 1)) {
										continue;
									}
									int contact_j = index_chain[j][0];
									int edge_j = index_chain[j][1];
									SurfaceMeshExact& mesh_j = offset_meshes[contact_j][edge_j];
									bool is_intersect;
									//if ((!CGAL::is_triangle_mesh(mesh_i)) || (!CGAL::is_triangle_mesh(mesh_j))) {
									//	std::cerr << "WARNING ContactModel::OffsetPolylines Mesh is not triangle mesh.\n";
									//	is_intersect = true;
									//}
									//else
									//{
									is_intersect = CGAL::Polygon_mesh_processing::do_intersect(mesh_i, mesh_j);
									//}
									if (is_intersect)
									{
										has_intersection[contact_i][edge_i] = true;
										has_intersection[contact_j][edge_j] = true;
										has_any_intersection = true;

										//cout << "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!ContactModel::BuildPartContacts: final iteration intersection between contact polyline "
										//	<< contact_i << " edge " << edge_i << " and contact polyline "
										//	<< contact_j << " edge " << edge_j << endl;

										// render the intersecting meshes for debugging
										//add mesh edges of mesh_i
										for (auto e_it = mesh_i.edges_begin(); e_it != mesh_i.edges_end(); ++e_it) {
											auto heh = mesh_i.halfedge(*e_it);
											auto from_vh = mesh_i.source(heh);
											auto to_vh = mesh_i.target(heh);
											auto p_from = mesh_i.point(from_vh);
											auto p_to = mesh_i.point(to_vh);
											_render->AddEdge(Eigen::Vector3d(p_from[0], p_from[1], p_from[2]),
												Eigen::Vector3d(p_to[0], p_to[1], p_to[2]), Eigen::Vector3d(1, 0, 1));
										}
										// add mesh edges of mesh_j
										for (auto e_it = mesh_j.edges_begin(); e_it != mesh_j.edges_end(); ++e_it) {
											auto heh = mesh_j.halfedge(*e_it);
											auto from_vh = mesh_j.source(heh);
											auto to_vh = mesh_j.target(heh);
											auto p_from = mesh_j.point(from_vh);
											auto p_to = mesh_j.point(to_vh);
											_render->AddEdge(Eigen::Vector3d(p_from[0], p_from[1], p_from[2]),
												Eigen::Vector3d(p_to[0], p_to[1], p_to[2]), Eigen::Vector3d(1, 1, 0));
										}

									}
									else
									{
										//cout << "ContactModel::BuildPartContacts: final iteration NO intersection between contact polyline "
										//	<< contact_i << " edge " << edge_i << " and contact polyline "
										//	<< contact_j << " edge " << edge_j << endl;
									}
								}
							}
						}
					}
				}

				// last iteration, no need to update
				break;
			}

			// update the key_length bounds
			for (int iContact = 0; iContact < contact_polyline_.size(); iContact++)
			{
				for (int iKey = 0; iKey < contact_polyline_[iContact].num_key_; iKey++)
				{
					if (key_has_intersection[iContact][iKey])
					{
						// intersecting, need to shrink
						key_length_upper_bound[iContact][iKey] = current_key_length[iContact][iKey];
					}
					else
					{
						// no intersection, can try larger offset
						key_length_lower_bound[iContact][iKey] = current_key_length[iContact][iKey];
					}
					double current_key_length_before_update = current_key_length[iContact][iKey];
					current_key_length[iContact][iKey] = 0.5 * (key_length_lower_bound[iContact][iKey] + key_length_upper_bound[iContact][iKey]);

					// update the key contact info in contact_polyline_
					contact_polyline_[iContact].key_contacts_[iKey].l_forward_ *= current_key_length[iContact][iKey] / current_key_length_before_update;
					contact_polyline_[iContact].key_contacts_[iKey].l_back_ *= current_key_length[iContact][iKey] / current_key_length_before_update;
					contact_polyline_[iContact].key_contacts_[iKey].UpdateSquareInfos();
				}				
			}

			UpdateContactPolylines_DefaultOffsetDirection();


		}
	}


	if (success)
	{
		// chain the offset polylines together for each part according to part_boundary_
		int part_num = part_boundary_.size();
		_polyline_chain.resize(part_num);
		_vertex_offset_direction.resize(part_num);
		_upward_offsets.resize(part_num);
		_downward_offsets.resize(part_num);
		_is_upward_collapsed.resize(part_num);
		_is_downward_collapsed.resize(part_num);
		for (int iPart = 0; iPart < part_num; iPart++)
		{
			const vector<std::pair<int, bool>>& part_boundary = part_boundary_[iPart];
			vector<Eigen::Vector3d> polyline_chain;
			vector<Eigen::Vector3d> vertex_offset_direction;
			vector<double> upward_offsets_part;
			vector<double> downward_offsets_part;
			vector<bool> is_upward_collapsed_part;
			vector<bool> is_downward_collapsed_part;
			for (int iPoly = 0; iPoly < part_boundary.size(); iPoly++)
			{
				const ContactPolyline& contact_polyline = contact_polyline_[part_boundary[iPoly].first];
				// gather points 
				vector<Eigen::Vector3d> polyline_points = all_polyline_points[part_boundary[iPoly].first];// size = 2 * contact_polyline.num_key_ + 2
				vector<Eigen::Vector3d> vertex_offset = contact_polyline.vertex_offset_directions_;
				vector<double> upward_offsets_polyline = upward_offsets_locals[part_boundary[iPoly].first];
				vector<double> downward_offsets_polyline = downward_offsets_locals[part_boundary[iPoly].first];
				vector<bool> is_upward_collapsed_polyline = is_upward_collapsed_locals[part_boundary[iPoly].first];
				vector<bool> is_downward_collapsed_polyline = is_downward_collapsed_locals[part_boundary[iPoly].first];
				if (part_boundary[iPoly].second == false)
				{
					// reverse the polyline points and offset directions
					std::reverse(polyline_points.begin(), polyline_points.end());
					std::reverse(vertex_offset.begin(), vertex_offset.end());
					std::reverse(upward_offsets_polyline.begin(), upward_offsets_polyline.end());
					std::reverse(downward_offsets_polyline.begin(), downward_offsets_polyline.end());
					std::reverse(is_upward_collapsed_polyline.begin(), is_upward_collapsed_polyline.end());
					std::reverse(is_downward_collapsed_polyline.begin(), is_downward_collapsed_polyline.end());
				}

				// add to polygon

				// polylines, skip the last point to avoid duplication
				for (size_t i = 0; i < polyline_points.size() - 1; i++)
				{
					polyline_chain.push_back(polyline_points[i]);
					vertex_offset_direction.push_back(vertex_offset[i]);
					upward_offsets_part.push_back(upward_offsets_polyline[i]);
					downward_offsets_part.push_back(downward_offsets_polyline[i]);
					is_upward_collapsed_part.push_back(is_upward_collapsed_polyline[i]);
					is_downward_collapsed_part.push_back(is_downward_collapsed_polyline[i]);
				}
				if (!is_part_closed_[iPart] && iPoly == part_boundary.size() - 1)
				{
					// last polyline of a open part, add last point
					polyline_chain.push_back(polyline_points.back());
					vertex_offset_direction.push_back(vertex_offset.back());
					upward_offsets_part.push_back(upward_offsets_polyline.back());
					downward_offsets_part.push_back(downward_offsets_polyline.back());
					is_upward_collapsed_part.push_back(is_upward_collapsed_polyline.back());
					is_downward_collapsed_part.push_back(is_downward_collapsed_polyline.back());
				}
			}

			_polyline_chain[iPart] = polyline_chain;
			_vertex_offset_direction[iPart] = vertex_offset_direction;
			_upward_offsets[iPart] = upward_offsets_part;
			_downward_offsets[iPart] = downward_offsets_part;
			_is_upward_collapsed[iPart] = is_upward_collapsed_part;
			_is_downward_collapsed[iPart] = is_downward_collapsed_part;
		}
	}

	return success;
}

bool ContactModel::OffsetPolylines(const vector<Eigen::Vector3d>& _polyline, bool _is_closed, const vector<Eigen::Vector3d>& _vertex_offset_direction, 
	vector<bool> edge_parallel_, SurfaceMesh& _contact_sequence_mesh, vector<double>& _upward_offsets, vector<double>& _downward_offsets, vector<bool>& _is_upward_collapsed, vector<bool>& _is_downward_collapsed, 
	vector<double> _vertex_max_offset, RenderElements* _render, bool _test_intersection) const
{
	// avoid fully collapsing by decrease mm a bit
	double decrease_eps = 1e-3;

	const double EPS = 1e-12;

	size_t N = _polyline.size();// number of vertices
	if (N == 0) return false;
	if (_vertex_offset_direction.size() != N) return false;

	// helpers for index wrap
	auto idx_prev = [&](int i)->int {
		if (i == 0) return _is_closed ? (int)N - 1 : -1;
		return i - 1;
		};
	auto idx_next = [&](int i)->int {
		if (i == (int)N - 1) return _is_closed ? 0 : -1;
		return i + 1;
		};

	// Build per-vertex lines (intersection of two planes)
	vector<Kernel::Line_3> L(N);// L[i]: line at vertex i
	for (int i = 0; i < (int)N; ++i) {
		Eigen::Vector3d dir = _vertex_offset_direction[i];
		Eigen::Vector3d dirn = dir.normalized();
		Kernel::Point_3 cPi = to_cgal_pt(_polyline[i]);
		Kernel::Point_3 cPiDir = to_cgal_pt(_polyline[i] + dirn);
		L[i] = Kernel::Line_3(cPi, cPiDir);

	}

	// For each vertex compute upward and downward offset candidates by intersecting L[i] with neighbors' lines
	// i.e. fill _upward_offsets and _downward_offsets
	//vertex_max_offset_up = _vertex_max_offset;
	vector<double> vertex_max_offset_up(N, upward_offset_max_);// try a large number
	if (part_graph_->GetPartNum() > 6)
	{
		vertex_max_offset_up = _vertex_max_offset;
	}
	_upward_offsets = vertex_max_offset_up;
	_downward_offsets = _vertex_max_offset;
	for (int i = 0; i < (int)N; ++i) {
		int ip = idx_prev(i);
		int in = idx_next(i);

		vector<double> cands_up;// upward offset candidates; max size = 2
		vector<double> cands_down;// downward offset candidates; max size = 2

		// Evaluate intersection with line k and collect offset candidates
		// k can be ip or in
		// if intersection exists, compute t along vertex offset direction
		// if t > 0, it's a downward offset candidate
		// if t < 0, it's an upward offset candidate
		auto eval_with = [&](int k) {
			if (k == -1) return;

			// extract line i and line k as point + direction (Eigen)
			Eigen::Vector3d p1 = to_eigen(L[i].point());
			Eigen::Vector3d u = to_eigen_vector(L[i].to_vector());// direction vector
			Eigen::Vector3d p2 = to_eigen(L[k].point());
			Eigen::Vector3d v = to_eigen_vector(L[k].to_vector());// direction vector

			// normalize directions if nonzero (keeps scale for t/s consistent)
			double un = u.norm();
			double vn = v.norm();
			if (un < EPS || vn < EPS) return;
			u /= un;
			v /= vn;

			// tolerance for the linear solve and distance test
			double SOLVE_EPS = 1e-12;
			double DIST_EPS = 1e-6; // adjust based on scene scale if needed

			double t_param = 0.0, s_param = 0.0;
			double dist = line_line_closest_points(p1, u, p2, v, SOLVE_EPS, t_param, s_param);

			if (dist <= DIST_EPS) {
				// compute midpoint of the closest pair as the intersection approximation
				Eigen::Vector3d cp1 = p1 + u * t_param;
				Eigen::Vector3d cp2 = p2 + v * s_param;
				Eigen::Vector3d p = 0.5 * (cp1 + cp2);

				Eigen::Vector3d Pi = _polyline[i];
				Eigen::Vector3d dir = _vertex_offset_direction[i];
				if (dir.squaredNorm() < EPS) return;
				Eigen::Vector3d dirn = dir.normalized();
				double t = (p - Pi).dot(dirn);
				if (t > EPS) cands_down.push_back(std::abs(t));
				else if (t < -EPS) cands_up.push_back(std::abs(t));
			}
			// otherwise treat as no intersection (too far / skew)
			};

		// this finds candidates from both neighbors; i.e. fill cands_up and cands_down
		if (ip != -1) eval_with(ip);
		if (in != -1) eval_with(in);

		if (!cands_up.empty()) {
			double mm = cands_up[0];
			for (double v : cands_up) if (v < mm) mm = v;
			mm = std::max(0.0, mm - decrease_eps);
			_upward_offsets[i] = std::min(mm, vertex_max_offset_up[i]);
		}
		else {
			_upward_offsets[i] = vertex_max_offset_up[i];
		}

		if (!cands_down.empty()) {
			double mm = cands_down[0];
			for (double v : cands_down) if (v < mm) mm = v;
			mm = std::max(0.0, mm - decrease_eps);
			_downward_offsets[i] = std::min(mm, _vertex_max_offset[i]);
		}
		else {
			_downward_offsets[i] = _vertex_max_offset[i];
		}
	}
	// when edge_parallel_ is true, find the required offset ratio of the two end vertices, and adjust offsets accordingly
	if (edge_parallel_.size() != 0)
	{
		for (int i = 0; i < (int)N; ++i) {
			int j = idx_next(i);
			if (j == -1) continue;
			if (edge_parallel_[i]) {
				// compute the required offset ratio
				// the vertical portion of the offset direction should be the same after balancing with the ratios
				Eigen::Vector3d edge_vecn = (_polyline[j] - _polyline[i]).normalized();
				Eigen::Vector3d dir_i = _vertex_offset_direction[i].normalized();
				Eigen::Vector3d dir_j = _vertex_offset_direction[j].normalized();
				Eigen::Vector3d vi = dir_i - dir_i.dot(edge_vecn) * edge_vecn;
				Eigen::Vector3d vj = dir_j - dir_j.dot(edge_vecn) * edge_vecn;
				double vi_n = vi.norm();
				double vj_n = vj.norm();
				if (vi_n < EPS || vj_n < EPS) {
					// cannot determine ratio, skip
					continue;
				}
				double required_ratio = vi_n / vj_n;// upward_offsets[j] / upward_offsets[i] should be this ratio
				// adjust upward offsets to the smaller one
				double current_ratio_up = _upward_offsets[j] / _upward_offsets[i];
				if (current_ratio_up > required_ratio) {
					// adjust upward_offsets[j] downward
					_upward_offsets[j] = _upward_offsets[i] * required_ratio;
				}
				else {
					// adjust upward_offsets[i] downward
					_upward_offsets[i] = _upward_offsets[j] / required_ratio;
				}
				// adjust downward offsets
				double current_ratio_down = _downward_offsets[j] / _downward_offsets[i];
				if (current_ratio_down > required_ratio) {
					// adjust downward_offsets[j] downward
					_downward_offsets[j] = _downward_offsets[i] * required_ratio;
				}
				else {
					// adjust downward_offsets[i] downward
					_downward_offsets[i] = _downward_offsets[j] / required_ratio;
				}

			}
		}
	}

	// Detect collapsed edges and record indices
	// constants (tune to your scene scale)
	const double ABS_COLLAPSE_EPS = 1e-12;
	const double REL_COLLAPSE_EPS = 1e-9;
	const double DIR_ZERO_EPS = 1e-12;
	_is_upward_collapsed.assign(N, false);// edge starting at i is collapsed upward
	_is_downward_collapsed.assign(N, false);// edge starting at i is collapsed downward
	for (int i = 0; i < (int)N; ++i) {
		int j = idx_next(i);
		if (j == -1) continue;

		// original edge length
		double edge_len = (_polyline[j] - _polyline[i]).norm();
		double collapse_eps = std::max(ABS_COLLAPSE_EPS, edge_len * REL_COLLAPSE_EPS);

		// normalized directions (safe when direction is nearly zero)
		Eigen::Vector3d di = _vertex_offset_direction[i];
		Eigen::Vector3d dj = _vertex_offset_direction[j];

		Eigen::Vector3d diri = (di.squaredNorm() <= DIR_ZERO_EPS) ? Eigen::Vector3d::Zero() : di.normalized();
		Eigen::Vector3d dirj = (dj.squaredNorm() <= DIR_ZERO_EPS) ? Eigen::Vector3d::Zero() : dj.normalized();

		// compute offset points for upward (opposite to vertex direction)
		Eigen::Vector3d pi_up = _polyline[i] - diri * _upward_offsets[i];
		Eigen::Vector3d pj_up = _polyline[j] - dirj * _upward_offsets[j];

		double len_up = (pj_up - pi_up).norm();
		if (len_up <= collapse_eps)
		{
			_is_upward_collapsed[i] = true;
		}

		// compute offset points for downward (along vertex direction)
		Eigen::Vector3d pi_down = _polyline[i] + diri * _downward_offsets[i];
		Eigen::Vector3d pj_down = _polyline[j] + dirj * _downward_offsets[j];

		double len_down = (pj_down - pi_down).norm();
		if (len_down <= collapse_eps)
		{
			_is_downward_collapsed[i] = true;
		}
	}

	// Now check for self-intersection of the swept-surface mesh
	bool is_construction_successful = true;

	if (_test_intersection)
	{
		// Build one combined swept mesh (triangulated quads) for both upward and downward swept surfaces
		SurfaceMeshExact swept_mesh;
		// We'll store vertex indices per original vertex and per direction to avoid duplications
		//vector<SurfaceMeshExact::Vertex_index> orig_vid(N);
		vector<SurfaceMeshExact::Vertex_index> up_vid(N);
		vector<SurfaceMeshExact::Vertex_index> down_vid(N);
		for (int i = 0; i < (int)N; ++i) {
			//orig_vid[i] = swept_mesh.add_vertex(SurfaceMeshExact::Point(_polyline[i][0], _polyline[i][1], _polyline[i][2]));

			Eigen::Vector3d dir = _vertex_offset_direction[i];
			double dn = dir.norm();
			Eigen::Vector3d dirn = (dn < EPS) ? Eigen::Vector3d::Zero() : dir.normalized();

			Eigen::Vector3d p_up = _polyline[i] - dirn * _upward_offsets[i];
			Eigen::Vector3d p_down = _polyline[i] + dirn * _downward_offsets[i];

			if (!_is_upward_collapsed[i])
			{
				up_vid[i] = swept_mesh.add_vertex(SurfaceMeshExact::Point(p_up[0], p_up[1], p_up[2]));
			}

			if (!_is_downward_collapsed[i])
			{
				down_vid[i] = swept_mesh.add_vertex(SurfaceMeshExact::Point(p_down[0], p_down[1], p_down[2]));
			}
		}
		// set the collapsed up_vid,down_vid to the next valid vertex to avoid invalid indices
		for (int i = 0; i < (int)N; ++i) {
			if (_is_upward_collapsed[i]) {
				// find next valid up_vid
				int j = idx_next(i);
				while (j != -1 && _is_upward_collapsed[j]) {
					j = idx_next(j);
				}
				if (j != -1) {
					up_vid[i] = up_vid[j];
				}
			}
			if (_is_downward_collapsed[i]) {
				// find next valid down_vid
				int j = idx_next(i);
				while (j != -1 && _is_downward_collapsed[j]) {
					j = idx_next(j);
				}
				if (j != -1) {
					down_vid[i] = down_vid[j];
				}
			}
		}

		// Create triangles for each edge, both directions
		for (int i = 0; i < (int)N; ++i) {
			int j = idx_next(i);
			if (j == -1) continue;

			//// Original edge vertices: oi, oj
			//auto oi = orig_vid[i];
			//auto oj = orig_vid[j];

			// Upward quad: (oi, oj, up_j, up_i) -> two triangles (oi, oj, up_j) and (oi, up_j, up_i)
			auto ui = up_vid[i];
			auto uj = up_vid[j];
			// Downward quad: (oi, oj, down_j, down_i)
			auto di = down_vid[i];
			auto dj = down_vid[j];
			if (di != dj)
			{
				swept_mesh.add_face(di, dj, uj);
			}
			if (ui != uj)
			{
				swept_mesh.add_face(di, uj, ui);
			}


			//swept_mesh.add_face(oi, dj, oj); // flip orientation to keep consistent normal if required
			//if (di != dj)
			//{
			//	swept_mesh.add_face(oi, di, dj);
			//}
		}

		//cout<< "OffsetPolylines: swept mesh has " << swept_mesh.number_of_vertices() << " vertices and "
		//	<< swept_mesh.number_of_faces() << " faces." << endl;

		vector<SurfaceMeshExact> offset_meshes; // individual offset meshes, testing intersections pairwise
		for (int iPoint = 0; iPoint < (int)N; ++iPoint) {
			int next = idx_next(iPoint);
			if (next == -1) continue;

			SurfaceMeshExact single_mesh;
			//// Original edge vertices: oi, oj
			//auto oi = single_mesh.add_vertex(SurfaceMeshExact::Point(_polyline[iPoint][0], _polyline[iPoint][1], _polyline[iPoint][2]));
			//auto oj = single_mesh.add_vertex(SurfaceMeshExact::Point(_polyline[next][0], _polyline[next][1], _polyline[next][2]));
			Eigen::Vector3d dir_current = _vertex_offset_direction[iPoint];
			double dir_currentn = dir_current.norm();
			Eigen::Vector3d dir_current_normalized = (dir_currentn < EPS) ? Eigen::Vector3d::Zero() : dir_current.normalized();
			Eigen::Vector3d dir = _vertex_offset_direction[next];
			double dirn_norm = dir.norm();
			Eigen::Vector3d dirn = (dirn_norm < EPS) ? Eigen::Vector3d::Zero() : dir.normalized();

			// Upward quad: (oi, oj, up_j, up_i) -> two triangles (oi, oj, up_j) and (oi, up_j, up_i)
			Eigen::Vector3d p_up_i = _polyline[iPoint] - dir_current_normalized * _upward_offsets[iPoint];
			Eigen::Vector3d p_up_j = _polyline[next] - dirn * _upward_offsets[next];
			auto ui = single_mesh.add_vertex(SurfaceMeshExact::Point(p_up_i[0], p_up_i[1], p_up_i[2]));
			auto uj = single_mesh.add_vertex(SurfaceMeshExact::Point(p_up_j[0], p_up_j[1], p_up_j[2]));
			// Downward quad: (oi, oj, down_j, down_i)
			Eigen::Vector3d p_down_i = _polyline[iPoint] + dir_current_normalized * _downward_offsets[iPoint];
			Eigen::Vector3d p_down_j = _polyline[next] + dirn * _downward_offsets[next];
			auto di = single_mesh.add_vertex(SurfaceMeshExact::Point(p_down_i[0], p_down_i[1], p_down_i[2]));
			auto dj = single_mesh.add_vertex(SurfaceMeshExact::Point(p_down_j[0], p_down_j[1], p_down_j[2]));
			single_mesh.add_face(di, dj, uj);
			single_mesh.add_face(di, uj, ui);

			offset_meshes.push_back(single_mesh);

			if (0 && _render != nullptr) {
				// render the oi, oj, up_i, up_j, down_i, down_j points and edges for the squares
				_render->AddPoint(Eigen::Vector3d(p_up_i[0], p_up_i[1], p_up_i[2]), Eigen::Vector3d(0, 1, 0));
				_render->AddPoint(Eigen::Vector3d(p_up_j[0], p_up_j[1], p_up_j[2]), Eigen::Vector3d(0, 1, 0));
				_render->AddPoint(Eigen::Vector3d(p_down_i[0], p_down_i[1], p_down_i[2]), Eigen::Vector3d(0, 0, 1));
				_render->AddPoint(Eigen::Vector3d(p_down_j[0], p_down_j[1], p_down_j[2]), Eigen::Vector3d(0, 0, 1));
				_render->AddPoint(Eigen::Vector3d(_polyline[iPoint][0], _polyline[iPoint][1], _polyline[iPoint][2]), Eigen::Vector3d(1, 0, 0));
				_render->AddPoint(Eigen::Vector3d(_polyline[next][0], _polyline[next][1], _polyline[next][2]), Eigen::Vector3d(1, 0, 0));
				// lines connecting oi to up_i and down_i
				_render->AddEdge(Eigen::Vector3d(_polyline[iPoint][0], _polyline[iPoint][1], _polyline[iPoint][2]),
					Eigen::Vector3d(p_up_i[0], p_up_i[1], p_up_i[2]), Eigen::Vector3d(0, 1, 0));
				_render->AddEdge(Eigen::Vector3d(_polyline[iPoint][0], _polyline[iPoint][1], _polyline[iPoint][2]),
					Eigen::Vector3d(p_down_i[0], p_down_i[1], p_down_i[2]), Eigen::Vector3d(0, 0, 1));
				// lines connecting oj to up_j and down_j
				_render->AddEdge(Eigen::Vector3d(_polyline[next][0], _polyline[next][1], _polyline[next][2]),
					Eigen::Vector3d(p_up_j[0], p_up_j[1], p_up_j[2]), Eigen::Vector3d(0, 1, 0));
				_render->AddEdge(Eigen::Vector3d(_polyline[next][0], _polyline[next][1], _polyline[next][2]),
					Eigen::Vector3d(p_down_j[0], p_down_j[1], p_down_j[2]), Eigen::Vector3d(0, 0, 1));
				//lines connecting oi to oj
				_render->AddEdge(Eigen::Vector3d(_polyline[iPoint][0], _polyline[iPoint][1], _polyline[iPoint][2]),
					Eigen::Vector3d(_polyline[next][0], _polyline[next][1], _polyline[next][2]), Eigen::Vector3d(1, 0, 0));

			}
		}

		// test intersections pairwise among offset_meshes
		// avoid testing neighboring meshes sharing an edge
		for (size_t i = 0; i < offset_meshes.size(); ++i) {
			for (size_t j = i + 2; j < offset_meshes.size(); ++j) {
				// skip neighboring meshes
				if ((i == 0 && j == offset_meshes.size() - 1 && _is_closed)) {
					continue;
				}
				bool is_intersect;
				if ((!CGAL::is_triangle_mesh(offset_meshes[i])) || (!CGAL::is_triangle_mesh(offset_meshes[j]))) {
					std::cerr << "WARNING ContactModel::OffsetPolylines Mesh is not triangle mesh.\n";
					is_intersect = true;
				}
				else
				{
					is_intersect = CGAL::Polygon_mesh_processing::do_intersect(offset_meshes[i], offset_meshes[j]);

					// visualize intersected meshes if needed
					if (is_intersect && _render != nullptr && 0) {
						// render mesh i in red
						for (auto f : offset_meshes[i].faces()) {
							std::vector<Eigen::Vector3d> f_pts;
							for (auto vhi : CGAL::vertices_around_face(offset_meshes[i].halfedge(f), offset_meshes[i])) {
								auto p = offset_meshes[i].point(vhi);
								f_pts.push_back(Eigen::Vector3d(CGAL::to_double(p.x()), CGAL::to_double(p.y()), CGAL::to_double(p.z())));
								_render->AddPoint(Eigen::Vector3d(CGAL::to_double(p.x()), CGAL::to_double(p.y()), CGAL::to_double(p.z())), Eigen::Vector3d(1, 0, 0));
							}
							// add edges
							for (size_t k = 0; k < f_pts.size(); ++k) {
								_render->AddEdge(f_pts[k], f_pts[(k + 1) % f_pts.size()], Eigen::Vector3d(1, 0, 0));
							}
						}
						// render mesh j in blue
						for (auto f : offset_meshes[j].faces()) {
							std::vector<Eigen::Vector3d> f_pts;
							for (auto vhi : CGAL::vertices_around_face(offset_meshes[j].halfedge(f), offset_meshes[j])) {
								auto p = offset_meshes[j].point(vhi);
								f_pts.push_back(Eigen::Vector3d(CGAL::to_double(p.x()), CGAL::to_double(p.y()), CGAL::to_double(p.z())));
								_render->AddPoint(Eigen::Vector3d(CGAL::to_double(p.x()), CGAL::to_double(p.y()), CGAL::to_double(p.z())), Eigen::Vector3d(0, 0, 1));
							}
							// add edges
							for (size_t k = 0; k < f_pts.size(); ++k) {
								_render->AddEdge(f_pts[k], f_pts[(k + 1) % f_pts.size()], Eigen::Vector3d(0, 0, 1));
							}
						}
					}
				}

				if (is_intersect) {
					is_construction_successful = false;
					break;
				}
			}
			if (is_construction_successful == false) {
				break;
			}
		}

	}

	// ========================================================================================
	// Build final contact sequence mesh
	// ========================================================================================

	// We'll store vertex indices per original vertex and per direction to avoid duplications
	vector<SurfaceMesh::Vertex_index> up_vid(N);
	vector<SurfaceMesh::Vertex_index> down_vid(N);
	for (int i = 0; i < (int)N; ++i) {

		Eigen::Vector3d dir = _vertex_offset_direction[i];
		double dn = dir.norm();
		Eigen::Vector3d dirn = (dn < EPS) ? Eigen::Vector3d::Zero() : dir.normalized();

		Eigen::Vector3d p_up = _polyline[i] - dirn * _upward_offsets[i];
		Eigen::Vector3d p_down = _polyline[i] + dirn * _downward_offsets[i];

		if (!_is_upward_collapsed[i])
		{
			up_vid[i] = _contact_sequence_mesh.add_vertex(SurfaceMesh::Point(p_up[0], p_up[1], p_up[2]));
		}

		if (!_is_downward_collapsed[i])
		{
			down_vid[i] = _contact_sequence_mesh.add_vertex(SurfaceMesh::Point(p_down[0], p_down[1], p_down[2]));
		}
	}
	// set the collapsed up_vid,down_vid to the next valid vertex to avoid invalid indices
	for (int i = 0; i < (int)N; ++i) {
		if (_is_upward_collapsed[i]) {
			// find next valid up_vid
			int j = idx_next(i);
			while (j != -1 && _is_upward_collapsed[j]) {
				j = idx_next(j);
			}
			if (j != -1) {
				up_vid[i] = up_vid[j];
			}
		}
		if (_is_downward_collapsed[i]) {
			// find next valid down_vid
			int j = idx_next(i);
			while (j != -1 && _is_downward_collapsed[j]) {
				j = idx_next(j);
			}
			if (j != -1) {
				down_vid[i] = down_vid[j];
			}
		}
	}

	// Create triangles for each edge, both directions
	for (int i = 0; i < (int)N; ++i) {
		int j = idx_next(i);
		if (j == -1) continue;

		//// Original edge vertices: oi, oj
		//auto oi = orig_vid[i];
		//auto oj = orig_vid[j];

		// Upward quad: (oi, oj, up_j, up_i) -> two triangles (oi, oj, up_j) and (oi, up_j, up_i)
		auto ui = up_vid[i];
		auto uj = up_vid[j];
		// Downward quad: (oi, oj, down_j, down_i)
		auto di = down_vid[i];
		auto dj = down_vid[j];
		if (di != dj)
		{
			_contact_sequence_mesh.add_face(di, dj, uj);
		}
		if (ui != uj)
		{
			_contact_sequence_mesh.add_face(di, uj, ui);
		}
	}

	////cout<< "OffsetPolylines: swept mesh has " << swept_mesh.number_of_vertices() << " vertices and "
	////	<< swept_mesh.number_of_faces() << " faces." << endl;
	//vector<SurfaceMesh::Vertex_index> vid_map(swept_mesh.number_of_vertices());
	//for (auto v : swept_mesh.vertices()) {
	//	auto p = swept_mesh.point(v);
	//	vid_map[v] = _contact_sequence_mesh.add_vertex(SurfaceMesh::Point(p.x(), p.y(), p.z()));
	//}
	//for (auto f : swept_mesh.faces()) {
	//	vector<SurfaceMesh::Vertex_index> face_vids;
	//	for (auto v : CGAL::vertices_around_face(swept_mesh.halfedge(f), swept_mesh)) {
	//		face_vids.push_back(vid_map[v]);
	//	}
	//	_contact_sequence_mesh.add_face(face_vids);
	//}

	return 	is_construction_successful;
}

bool ContactModel::OffsetPolylines(const vector<Eigen::Vector3d>& _polyline, bool _is_closed, const vector<Eigen::Vector3d>& _vertex_offset_direction,
	vector<bool> edge_parallel_, SurfaceMesh& _contact_sequence_mesh,
	vector<double>& _upward_offsets, vector<double>& _downward_offsets,
	vector<bool>& _is_upward_collapsed, vector<bool>& _is_downward_collapsed, double _max_offset, RenderElements* _render, bool _test_intersection) const
{
	// set per-vertex max offset
	size_t N = _polyline.size();// number of vertices
	vector<double> vertex_max_offset(N, _max_offset);
	return OffsetPolylines(_polyline, _is_closed, _vertex_offset_direction, edge_parallel_, _contact_sequence_mesh,
		_upward_offsets, _downward_offsets, _is_upward_collapsed, _is_downward_collapsed, vertex_max_offset, _render, _test_intersection);
}

bool ContactModel::OffsetPolylines(
	const vector<Eigen::Vector3d>& _polyline,
	bool _is_closed,
	const vector<Eigen::Vector3d>& _vertex_offset_direction,
	SurfaceMesh& _contact_sequence_mesh,
	vector<double>& _upward_offsets,
	vector<double>& _downward_offsets,
	vector<bool>& _is_upward_collapsed,
	vector<bool>& _is_downward_collapsed,
	double _max_offset, RenderElements* _render) const
{
	return OffsetPolylines(_polyline, _is_closed, _vertex_offset_direction, vector<bool>(), _contact_sequence_mesh,
		_upward_offsets, _downward_offsets, _is_upward_collapsed, _is_downward_collapsed, _max_offset, _render);
}

void ContactModel::FindPointOnPolyline(const double& _t, const vector<Eigen::Vector3d>& _polyline, const double& _full_length,
	Eigen::Vector3d& _out, int& _segment) const
{
	if (_polyline.size() == 0)
	{
		cout << "!!!!!!!!!!!!!WARNING!!!!!!!!!!! ContactModel::FindPointOnPolyline: polyline is empty!" << endl;
		return;
	}

	double target_t = _t;
	//if (target_t < 0.0)
	//{
	//	target_t = 0.0;
	//}
	//else if (target_t > 1.0)
	//{
	//	target_t = 1.0;
	//}
	double target_length = target_t * _full_length;
	for (int iSeg = 0; iSeg < _polyline.size() - 1; ++iSeg)
	{
		Eigen::Vector3d p1 = _polyline[iSeg];
		Eigen::Vector3d p2 = _polyline[iSeg + 1];
		double seg_length = (p2 - p1).norm();
		if (target_length <= seg_length)
		{
			// this is the segment
			double ratio = target_length / seg_length;
			_out = p1 + ratio * (p2 - p1);
			_segment = iSeg;
			return;
		}
		else
		{
			target_length -= seg_length;
		}
	}
	assert(false); // should not reach here
}

// ContactPolyline::SaveContactPolyline
void ContactModel::ContactPolyline::SaveContactPolyline(const string& _full_file_path) const
{
	std::ofstream out(_full_file_path);
	if (!out.is_open())
	{
		std::cerr << "ContactPolyline::SaveContactPolyline: cannot open file: " << _full_file_path << std::endl;
		return;
	}

	out << std::fixed << std::setprecision(12);

	// Header
	out << "# ContactPolyline\n";

	// key contact pair
	out << "key_contact_pair: " << key_contact_pair_[0] << " " << key_contact_pair_[1] << "\n";

	// num_key and orientations
	out << "num_key: " << num_key_ << "\n";
	out << "key_orientation: ";
	for (size_t i = 0; i < key_orientation_.size(); ++i)
		out << (key_orientation_[i] ? "1" : "0") << (i + 1 < key_orientation_.size() ? " " : "\n");
	if (key_orientation_.size() == 0)
	{
		out << "null\n";
	}

	// start / end indices
	out << "start: " << start_ << "\n";
	out << "end: " << end_ << "\n";

	// start_position and end_position (may be null)
	out << "start_position: ";
	if (start_position_) { writeVec3(out, *start_position_); out << "\n"; }
	else out << "null\n";

	out << "end_position: ";
	if (end_position_) { writeVec3(out, *end_position_); out << "\n"; }
	else out << "null\n";

	// offset_directions
	out << "offset_directions_count: " << offset_directions_.size() << "\n";
	for (size_t i = 0; i < offset_directions_.size(); ++i)
	{
		out << "offset_direction[" << i << "]: ";
		writeVec3(out, offset_directions_[i]);
		out << "\n";
	}

	// key_contacts
	out << "key_contacts_count: " << key_contacts_.size() << "\n";
	for (size_t i = 0; i < key_contacts_.size(); ++i)
	{
		const ContactModel::KeyContact& kc = key_contacts_[i];
		out << "key_contact[" << i << "]:\n";
		out << "  t: " << kc.t_ << "\n";
		out << "  offset_up_down: " << kc.offset_up_down_ << "\n";
		out << "  center: "; writeVec3(out, kc.center_); out << "\n";
		out << "  angle: " << kc.angle_ << "\n";
		out << "  axis_x: "; writeVec3(out, kc.axis_x_); out << "\n";
		out << "  axis_y: "; writeVec3(out, kc.axis_y_); out << "\n";
		out << "  part_from: " << kc.part_from_ << "\n";
		out << "  part_to: " << kc.part_to_ << "\n";
		out << "  relative_velocity: "; writeVec3(out, kc.relative_velocity_); out << "\n";
		out << "  l_up: " << kc.l_up_ << "\n";
		out << "  l_down: " << kc.l_down_ << "\n";
		out << "  l_forward: " << kc.l_forward_ << "\n";
		out << "  l_back: " << kc.l_back_ << "\n";
	}

	out.close();
}

// Save mesh (OpenPolyMesh) to OBJ using OpenMesh writer
void ContactModel::SaveMeshToOBJ(const OpenPolyMesh& _mesh, const string& _file_path, const string& _file_name) const
{
	std::error_code ec;
	std::filesystem::path folder(_file_path);
	if (!folder.empty() && !std::filesystem::exists(folder))
	{
		std::filesystem::create_directories(folder);
	}

	std::filesystem::path full = folder / (_file_name + ".obj");
	std::string full_s = full.string();

	OpenMesh::IO::Options opt;
	bool ok = OpenMesh::IO::write_mesh(_mesh, full_s, opt);
	if (!ok)
	{
		std::cerr << "ContactModel::SaveMeshToOBJ: write_mesh failed: " << full_s << std::endl;
	}
}

// Save whole contact model: base surface, parameters, contact polylines, junctions and part graph (if present)
void ContactModel::SaveContactModel(const string& _file_path) const
{
	// ensure folder exists
	std::filesystem::path folder(_file_path);
	if (folder.empty())
		folder = std::filesystem::current_path();

	if (!std::filesystem::exists(folder))
	{
		std::error_code ec;
		if (!std::filesystem::create_directories(folder, ec))
		{
			std::cerr << "ContactModel::SaveContactModel: cannot create directory " << folder << " : " << ec.message() << std::endl;
			return;
		}
	}

	// 1) Save base surface
	if (base_surface_)
	{
		try
		{
			SaveMeshToOBJ(*base_surface_, folder.string(), "base_surface");
		}
		catch (const std::exception& e)
		{
			std::cerr << "ContactModel::SaveContactModel: failed saving base surface: " << e.what() << std::endl;
		}
	}

	// 2) Save part graph (if available)
	if (part_graph_)
	{
		try
		{
			const std::string part_graph_file = (folder / "part_graph.txt").string();
			part_graph_->SavePartGraph(part_graph_file);
		}
		catch (const std::exception& e)
		{
			std::cerr << "ContactModel::SaveContactModel: failed saving part graph: " << e.what() << std::endl;
		}
	}

	// 3) Save parameters
	{
		std::ofstream out((folder / "Parameters.txt").string());
		if (out.is_open())
		{
			out << std::fixed << std::setprecision(12);
			out << "# ContactModel Parameters\n";
			out << "is_closed: " << (is_closed_ ? "1" : "0") << "\n";
			out << "offset_distance: " << offset_distance_ << "\n";
			out << "large_radius: " << large_radius_ << "\n";
			out << "small_radius: " << small_radius_ << "\n";
			out << "upward_offset_max: " << upward_offset_max_ << "\n";
			out << "plane_center: "; writeVec3(out, plane_center_); out << "\n";

			// key_contact_pairs
			out << "all_contact_pairs_count: " << all_contact_pairs_.size() << "\n";
			for (size_t i = 0; i < all_contact_pairs_.size(); ++i)
			{
				out << "all_contact_pair[" << i << "]: " << all_contact_pairs_[i][0] << " " << all_contact_pairs_[i][1] << "\n";
			}

			out.close();
		}
		else
		{
			std::cerr << "ContactModel::SaveContactModel: cannot open Parameters.txt for writing in " << folder << std::endl;
		}
	}

	// 4) Save initial contact polylines if present
	for (size_t i = 0; i < contact_polyline_.size(); ++i)
	{
		std::ostringstream oss;
		oss << "ContactPolyline_" << i << ".txt";
		std::string fname = oss.str();
		try
		{
			contact_polyline_[i].SaveContactPolyline((folder / fname).string());
		}
		catch (const std::exception& e)
		{
			std::cerr << "ContactModel::SaveContactModel: failed saving contact polyline " << i << " : " << e.what() << std::endl;
		}
	}

	// 5) Save junction points
	{
		std::ofstream out((folder / "AllJunctionPoints.txt").string());
		if (out.is_open())
		{
			out << "# JunctionPoints\n";
			out << "count: " << junction_points_.size() << "\n";
			for (size_t i = 0; i < junction_points_.size(); ++i)
			{
				const ContactModel::JunctionPoint& jp = junction_points_[i];
				out << "junction[" << i << "].initial_position: "; writeVec3(out, jp.initial_position_); out << "\n";
				out << "junction[" << i << "].position: "; writeVec3(out, jp.position_); out << "\n";
				out << "junction[" << i << "].u v w: " << jp.u_ << " " << jp.v_ << " " << jp.w_ << "\n";

				out << "junction[" << i << "].part_indices: ";
				for (size_t k = 0; k < jp.part_indices_.size(); ++k)
					out << jp.part_indices_[k] << (k + 1 < jp.part_indices_.size() ? " " : "\n");

				out << "junction[" << i << "].contact_polyline_indices: ";
				for (size_t k = 0; k < jp.contact_polyline_indices_.size(); ++k)
					out << jp.contact_polyline_indices_[k] << (k + 1 < jp.contact_polyline_indices_.size() ? " " : "\n");

				out << "junction[" << i << "].is_start_point: ";
				for (size_t k = 0; k < jp.is_start_point_.size(); ++k)
					out << (jp.is_start_point_[k] ? "1" : "0") << (k + 1 < jp.is_start_point_.size() ? " " : "\n");

				out << "junction[" << i << "].tangents: ";
				writeVec3(out, jp.tangent0_); out << " ; "; writeVec3(out, jp.tangent1_); out << "\n";
				out << "junction[" << i << "].normal: "; writeVec3(out, jp.normal_); out << "\n";
			}
			out.close();
		}
		else
		{
			std::cerr << "ContactModel::SaveContactModel: cannot open AllJunctionPoints.txt for writing in " << folder << std::endl;
		}
	}

	// 6) Save initial-polyline large data (initial_contact_polyline_, initial_contact_edges_, full_lengths_,
	//    part_junction_points_, part_boundary_, is_part_closed_) into a single file.
	//    This uses the member function to centralize that logic.
	try
	{
		SaveInitialPolylineFile(folder.string());
	}
	catch (const std::exception& e)
	{
		std::cerr << "ContactModel::SaveContactModel: SaveInitialPolylineFile failed: " << e.what() << std::endl;
	}
}

void ContactModel::SaveInitialPolylineFile(const string& _file_path) const
{
    std::filesystem::path folder(_file_path);
    if (!folder.empty() && !std::filesystem::exists(folder)) {
        std::error_code ec;
        std::filesystem::create_directories(folder, ec);
    }

    std::ofstream out((folder / "initial_polyline.txt").string());
    if (!out.is_open()) {
        std::cerr << "ContactModel::SaveInitialPolylineFile: cannot open " << (folder / "initial_polyline.txt").string() << "\n";
        return;
    }
    out << std::setprecision(12) << std::fixed;

    // initial_contact_polyline_
    out << "# initial_contact_polyline\n";
    out << initial_contact_polyline_.size() << "\n";
    for (const auto &poly : initial_contact_polyline_) {
        out << poly.size() << "\n";
        for (const auto &p : poly) {
            out << p.x() << " " << p.y() << " " << p.z() << "\n";
        }
    }

    // initial_contact_edges_ - save halfedge indices (int), -1 for invalid
    out << "# initial_contact_edges\n";
    out << initial_contact_edges_.size() << "\n";
    for (const auto &edges : initial_contact_edges_) {
        out << edges.size() << "\n";
        for (const auto &heh : edges) {
            out << heh.idx() << " ";
        }
        out << "\n";
    }

    // full_lengths_
    out << "# full_lengths\n";
    out << full_lengths_.size() << "\n";
    for (double v : full_lengths_) out << v << "\n";

    // part_junction_points_
    out << "# part_junction_points\n";
    out << part_junction_points_.size() << "\n";
    for (const auto &vec : part_junction_points_) {
        out << vec.size();
        for (int x : vec) out << " " << x;
        out << "\n";
    }

    // part_boundary_ (pair<int,bool>)
    out << "# part_boundary\n";
    out << part_boundary_.size() << "\n";
    for (const auto &vec : part_boundary_) {
        out << vec.size();
        for (const auto &pr : vec) out << " " << pr.first << " " << (pr.second ? 1 : 0);
        out << "\n";
    }

    // is_part_closed_
    out << "# is_part_closed\n";
    out << is_part_closed_.size() << "\n";
    for (bool b : is_part_closed_) out << (b ? 1 : 0) << "\n";

    out.close();
 }

bool ContactModel::LoadContactModel(const string& _file_path, const OpenPolyMesh* _base_surface, const PartGraph* _part_graph)
{
    std::filesystem::path folder(_file_path);
    if (!std::filesystem::exists(folder)) {
        std::cerr << "ContactModel::LoadContactModel: folder does not exist: " << folder << std::endl;
        return false;
    }

    // set base_surface_ and part_graph_
    base_surface_ = _base_surface;
    if (_part_graph) part_graph_ = _part_graph;

    // 1) Read Parameters.txt
    {
        std::ifstream in((folder / "Parameters.txt").string());
        if (!in.is_open()) {
            std::cerr << "ContactModel::LoadContactModel: cannot open Parameters.txt\n";
            return false;
        }
        std::string key;
        while (in >> key) {
			if (key == "is_closed:") {
				int v; in >> v; is_closed_ = (v != 0);
			}
            else if (key == "offset_distance:") {
                in >> offset_distance_;
            } else if (key == "large_radius:") {
                in >> large_radius_;
            } else if (key == "small_radius:") {
                in >> small_radius_;
            } else if (key == "upward_offset_max:") {
                in >> upward_offset_max_;
            } else if (key == "plane_center:") {
                in >> plane_center_.x() >> plane_center_.y() >> plane_center_.z();
            } else if (key == "all_contact_pairs_count:") {
                size_t n; in >> n;
                all_contact_pairs_.clear();
                for (size_t i = 0; i < n; ++i) {
                    std::string pair_key;
                    in >> pair_key; // "key_contact_pair[i]:"
                    int a, b; in >> a >> b;
                    all_contact_pairs_.push_back({a,b});
                }
            } else {
                // skip rest of line
                std::string rest;
                std::getline(in, rest);
            }
        }
        in.close();
    }

    // 2) Load ContactPolyline files (we will parse minimal set: key_contact_pair_, num_key_, key_orientation_ and key_contacts if needed)
    contact_polyline_.clear();
    for (size_t i = 0; ; ++i) {
        std::ostringstream oss; oss << "ContactPolyline_" << i << ".txt";
        auto path = folder / oss.str();
        if (!std::filesystem::exists(path)) break;

        std::ifstream in(path.string());
        if (!in.is_open()) {
            std::cerr << "ContactModel::LoadContactModel: cannot open " << path.string() << std::endl;
            continue;
        }
        ContactPolyline poly;
        poly.key_contacts_.clear();
        poly.key_orientation_.clear();
        poly.offset_directions_.clear();
        poly.plane_normals_.clear();
        poly.vertex_offset_directions_.clear();

        std::string line;
        while (std::getline(in, line)) {
            if (line.empty()) continue;
            std::istringstream iss(line);
            std::string tag;
            iss >> tag;
            if (tag == "key_contact_pair:") {
                int a,b; iss >> a >> b; poly.key_contact_pair_ = {a,b};
            } else if (tag == "num_key:") {
                iss >> poly.num_key_;
            } else if (tag == "key_orientation:") {
                poly.key_orientation_.clear();
                int bit;
                while (iss >> bit) poly.key_orientation_.push_back(bit != 0);
				//std::string rest;
				//if (!(iss >> rest)) {
				//	// no tokens after tag
				//}
				//else if (rest == "null") {
				//	// explicit null, leave vector empty
				//}
				//else {
				//	// parse first token as int
				//	int bit;
				//	std::istringstream restStream(rest);
				//	if (restStream >> bit) {
				//		poly.key_orientation_.push_back(bit != 0);
				//		while (iss >> bit) poly.key_orientation_.push_back(bit != 0);
				//	}
				//	else {
				//		// handle parse error
				//	}
				//}
            } else if (tag == "start:") {
                iss >> poly.start_;
            } else if (tag == "end:") {
                iss >> poly.end_;
            } else if (tag == "offset_directions_count:") {
                int cnt; iss >> cnt;
                poly.offset_directions_.resize(cnt);
                for (int j = 0; j < cnt; ++j) {
                    std::string l; std::getline(in, l);
                    std::istringstream iss2(l);
					std::string label; iss2 >> label;
                    Eigen::Vector3d v; iss2 >> v.x() >> v.y() >> v.z();
                    poly.offset_directions_[j] = v;
                }
            } else if (tag == "key_contacts_count:") {
                int cnt; iss >> cnt;
                poly.key_contacts_.resize(cnt);
                for (int k = 0; k < cnt; ++k) {
                    // read until "key_contact[k]:" line then parse a fixed number of lines we wrote in SaveContactPolyline
                    // For robustness, read fields by looking at line prefixes.
                    std::string subline;
                    ContactModel::KeyContact kc;
                    // default init
                    kc.t_ = 0; kc.offset_up_down_ = 0; kc.angle_ = 0;
                    kc.l_up_ = kc.l_down_ = kc.l_forward_ = kc.l_back_ = 0;
                    kc.part_from_ = kc.part_to_ = -1;
                    while (std::getline(in, subline)) {
                        if (subline.empty()) break;
                        std::istringstream issk(subline);
                        std::string ttag; issk >> ttag;
                        if (ttag == "key_contact[" || ttag.rfind("key_contact[",0)==0) {
                            // ignore header line
                            continue;
                        } else if (ttag == "t:") {
                            issk >> kc.t_;
                        } else if (ttag == "offset_up_down:" ) {
                            issk >> kc.offset_up_down_;
                        } else if (ttag == "center:") {
                            issk >> kc.center_.x() >> kc.center_.y() >> kc.center_.z();
                        } else if (ttag == "angle:") {
                            issk >> kc.angle_;
                        } else if (ttag == "axis_x:") {
                            issk >> kc.axis_x_.x() >> kc.axis_x_.y() >> kc.axis_x_.z();
                        } else if (ttag == "axis_y:") {
                            issk >> kc.axis_y_.x() >> kc.axis_y_.y() >> kc.axis_y_.z();
                        } else if (ttag == "part_from:") {
                            issk >> kc.part_from_;
                        } else if (ttag == "part_to:") {
                            issk >> kc.part_to_;
                        } else if (ttag == "relative_velocity:") {
                            issk >> kc.relative_velocity_.x() >> kc.relative_velocity_.y() >> kc.relative_velocity_.z();
                        } else if (ttag == "l_up:") {
                            issk >> kc.l_up_;
                        } else if (ttag == "l_down:") {
                            issk >> kc.l_down_;
                        } else if (ttag == "l_forward:") {
                            issk >> kc.l_forward_;
                        } else if (ttag == "l_back:") {
                            issk >> kc.l_back_;
							break;// done this key contact block
                        } 
						//else if (ttag == "corners_count:") {
      //                      int cc; issk >> cc;
      //                      kc.corners_.resize(cc);
      //                      for (int ci = 0; ci < cc; ++ci) {
      //                          std::string cl; std::getline(in, cl);
      //                          std::istringstream clss(cl);
      //                          std::string dummy; clss >> dummy; // "corner[idx]:"
      //                          clss >> kc.corners_[ci].x() >> kc.corners_[ci].y() >> kc.corners_[ci].z();
      //                      }
      //                      break; 
      //                  }

                    }
                    poly.key_contacts_[k] = kc;
					poly.key_contacts_[k].UpdateSquareInfos();
                }
            }
        }
        in.close();
        // link start_position_ and end_position_ to existing junction_points_ later in Load step.
        contact_polyline_.push_back(poly);
    }

    // 3) Read AllJunctionPoints.txt
    {		
		std::ifstream in((folder / "AllJunctionPoints.txt").string());
        if (!in.is_open())
        {
            throw std::runtime_error("ContactModel::ReadContactModel: cannot open AllJunctionPoints.txt");
        }
        std::string line;
        // skip header token(s)
        // first non-empty token expected: count: N
        while (std::getline(in, line))
        {
            if (line.find("count:") != std::string::npos)
            {
                std::istringstream iss(line);
                std::string tmp; iss >> tmp; // "count:"
                size_t n; iss >> n;
                junction_points_.clear();
                junction_points_.resize(n);
                // parse n junction blocks
                for (size_t i = 0; i < n; ++i)
                {
                    // read lines until we fill junction i
                    while (std::getline(in, line))
                    {
                        if (line.empty()) continue;
                        if (/*line.find("junction[") != std::string::npos && */line.find(".initial_position:") != std::string::npos)
                        {
                            // initial_position
                            std::istringstream iss2(line);
                            std::string junk; iss2 >> junk; // junction[i].initial_position:
                            double x, y, z; iss2 >> x >> y >> z;
                            junction_points_[i].initial_position_ = Eigen::Vector3d(x, y, z);
                        }
                        else if (line.find(".position:") != std::string::npos)
                        {
                            std::istringstream iss2(line);
                            std::string junk; iss2 >> junk;
                            double x, y, z; iss2 >> x >> y >> z;
                            junction_points_[i].position_ = Eigen::Vector3d(x, y, z);
                        }
                        else if (line.find(".u v w:") != std::string::npos)
                        {
                            std::istringstream iss2(line);
                            std::string junk; iss2 >> junk >> junk >> junk; // junction[].u v w:
                            double u, v, w; iss2 >> u >> v >> w;
                            junction_points_[i].u_ = u;
                            junction_points_[i].v_ = v;
                            junction_points_[i].w_ = w;
                        }
                        else if (line.find(".part_indices:") != std::string::npos)
                        {
                            junction_points_[i].part_indices_.clear();
                            std::istringstream iss2(line);
                            std::string head; iss2 >> head; // "junction[].part_indices:"
                            int id;
                            while (iss2 >> id) junction_points_[i].part_indices_.push_back(id);
                        }
                        else if (line.find(".contact_polyline_indices:") != std::string::npos)
                        {
                            junction_points_[i].contact_polyline_indices_.clear();
                            std::istringstream iss2(line);
                            std::string head; iss2 >> head;
                            int id;
                            while (iss2 >> id) junction_points_[i].contact_polyline_indices_.push_back(id);
                        }
                        else if (line.find(".is_start_point:") != std::string::npos)
                        {
                            junction_points_[i].is_start_point_.clear();
                            std::istringstream iss2(line);
                            std::string head; iss2 >> head;
                            int b;
                            while (iss2 >> b) junction_points_[i].is_start_point_.push_back(b != 0);
                        }
                        else if (line.find(".tangents:") != std::string::npos)
                        {
                            // format: junction[].tangents: x y z ; x y z
                            auto pos = line.find(".tangents:");
                            std::string rest = line.substr(pos + std::string(".tangents:").size());
                            // split by ';'
                            auto sep = rest.find(';');
                            std::string a = rest.substr(0, sep);
                            std::string b = (sep != std::string::npos) ? rest.substr(sep + 1) : std::string();
                            std::istringstream issA(a), issB(b);
                            Eigen::Vector3d t0, t1;
                            issA >> t0.x() >> t0.y() >> t0.z();
                            issB >> t1.x() >> t1.y() >> t1.z();
                            junction_points_[i].tangent0_ = t0;
                            junction_points_[i].tangent1_ = t1;
                        }
                        else if (line.find(".normal:") != std::string::npos)
                        {
                            std::istringstream iss2(line);
                            std::string head; iss2 >> head;
                            Eigen::Vector3d n; iss2 >> n.x() >> n.y() >> n.z();
                            junction_points_[i].normal_ = n;
                            break; // finished junction block
                        }
                    }
                }
                break; // done reading count block
            }
        }
        in.close();
        
        // else file absent -> leave junction_points_ empty
    }

    // 4) Read initial_polyline.txt (this contains initial_contact_polyline_, initial_contact_edges_, full_lengths_, part_junction_points_, part_boundary_, is_part_closed_)
    {
        std::ifstream in((folder / "initial_polyline.txt").string());
        if (!in.is_open()) {
            std::cerr << "ContactModel::LoadContactModel: cannot open initial_polyline.txt\n";
            // Not fatal - some older saves may not include it.
        } else {
			std::string line;
			// Skip comment line starting with '#'
			std::getline(in, line);

            // initial_contact_polyline_
            size_t nPolylines = 0;
            in >> nPolylines;
            initial_contact_polyline_.clear();
            initial_contact_polyline_.resize(nPolylines);
            for (size_t i = 0; i < nPolylines; ++i) {
                size_t m; in >> m;
                initial_contact_polyline_[i].resize(m);
                for (size_t j = 0; j < m; ++j) {
                    double x,y,z; in >> x >> y >> z;
                    initial_contact_polyline_[i][j] = Eigen::Vector3d(x,y,z);
                }
            }

			// Skip comment line starting with '#'
			in.ignore(std::numeric_limits<std::streamsize>::max(), '\n'); // flush newline
			std::getline(in, line);
            // initial_contact_edges_
            size_t nEdgesVec = 0; in >> nEdgesVec;
            initial_contact_edges_.clear();
            initial_contact_edges_.resize(nEdgesVec);
            for (size_t i = 0; i < nEdgesVec; ++i) {
                size_t m; in >> m;
                initial_contact_edges_[i].resize(m);
                for (size_t j = 0; j < m; ++j) {
                    int idx; in >> idx;
					initial_contact_edges_[i][j] = base_surface_->halfedge_handle((int)idx);
                }
            }

			// Skip comment line starting with '#'
			in.ignore(std::numeric_limits<std::streamsize>::max(), '\n'); // flush newline
			std::getline(in, line);
            // full_lengths_
            size_t nFull = 0; in >> nFull;
            full_lengths_.clear();
            full_lengths_.resize(nFull);
            for (size_t i = 0; i < nFull; ++i) in >> full_lengths_[i];

			// Skip comment line starting with '#'
			in.ignore(std::numeric_limits<std::streamsize>::max(), '\n'); // flush newline
			std::getline(in, line);
            // part_junction_points_
            size_t pj_count = 0; in >> pj_count;
            part_junction_points_.clear();
            part_junction_points_.resize(pj_count);
            for (size_t i = 0; i < pj_count; ++i) {
                size_t cnt; in >> cnt;
                part_junction_points_[i].resize(cnt);
                for (size_t j = 0; j < cnt; ++j) in >> part_junction_points_[i][j];
            }

			// Skip comment line starting with '#'
			in.ignore(std::numeric_limits<std::streamsize>::max(), '\n'); // flush newline
			std::getline(in, line);
            // part_boundary_
            size_t pb_count = 0; in >> pb_count;
            part_boundary_.clear();
            part_boundary_.resize(pb_count);
			in.ignore(std::numeric_limits<std::streamsize>::max(), '\n'); // flush newline
            for (size_t i = 0; i < pb_count; ++i) {
				std::getline(in, line);
				std::istringstream iss(line);
				size_t cnt; iss >> cnt;
				part_boundary_[i].clear();
				for (size_t j = 0; j < cnt; ++j) {
					int idx, b; iss >> idx >> b;
					part_boundary_[i].push_back({ idx, b != 0 });
				}
            }

			// Skip comment line starting with '#'
			in.ignore(std::numeric_limits<std::streamsize>::max(), '\n'); // flush newline
			//std::getline(in, line);
            // is_part_closed_
            size_t ipc = 0; in >> ipc;
            is_part_closed_.clear();
            is_part_closed_.resize(ipc);
            for (size_t i = 0; i < ipc; ++i) { int b; in >> b; is_part_closed_[i] = (b != 0); }

            in.close();
        }
    }



    // After loading minimal saved state, recompute derived structures.
		
	// for the start_position and end_position_ pointer, we need to reset it to point to the corresponding initial position in other
	for (size_t i = 0; i < contact_polyline_.size(); i++)
	{
		contact_polyline_[i].start_position_ = &junction_points_[contact_polyline_[i].start_].position_;
		contact_polyline_[i].end_position_ = &junction_points_[contact_polyline_[i].end_].position_;
	}

    // Call UpdateContactPolylines_DefaultOffsetDirection to recompute derived infos (if appropriate)
    try {
        //UpdateContactPolylines_DefaultOffsetDirection();
		UpdateContactPolylines();
    } catch (...) {
        // non-fatal
    }

    return true;
}

void ContactModel::Clear()
{
	base_surface_ = nullptr;
	part_graph_ = nullptr;
	is_closed_ = false;
	offset_distance_ = 0.0;
	large_radius_ = 0.0;
	small_radius_ = 0.0;
	upward_offset_max_ = 0.0;
	plane_center_ = Eigen::Vector3d::Zero();
	all_contact_pairs_.clear();
	contact_polyline_.clear();
	junction_points_.clear();
	initial_contact_polyline_.clear();
	initial_contact_edges_.clear();
	full_lengths_.clear();
	part_junction_points_.clear();
	part_boundary_.clear();
	is_part_closed_.clear();
}


// returns minimal distance between two infinite lines and the params t,s of closest points
double ContactModel::line_line_closest_points(
	const Eigen::Vector3d& p1, const Eigen::Vector3d& u,
	const Eigen::Vector3d& p2, const Eigen::Vector3d& v,
	double eps, double& t_out, double& s_out) const
{
	// u and v are direction vectors (not necessarily normalized)
	// t and s are parameters along the lines

	// minimize |(p1+tu) - (p2+sv)|^2
	// solve AX = b in least-squares sense is equivalent to
	// A^T A X = A^T b
	// in this case: 
	// A = [ u  -v ]
	// b = [ w0 ]
	// so
	// [a  -b][t] = [ d]
	// [-b  c][s] = [-e]
	// Cramer's rule
	// denom = ac - b^2
	// t = (be - cd) / denom
	// s = (ae - bd) / denom

	Eigen::Vector3d w0 = p1 - p2;
	double a = u.dot(u);
	double b = u.dot(v);
	double c = v.dot(v);
	double d = u.dot(w0);
	double e = v.dot(w0);
	double denom = a * c - b * b;
	if (std::abs(denom) > eps) {
		t_out = (b * e - c * d) / denom;
		s_out = (a * e - b * d) / denom;
		Eigen::Vector3d cp1 = p1 + u * t_out;
		Eigen::Vector3d cp2 = p2 + v * s_out;
		return (cp1 - cp2).norm();
	}
	else {
		// nearly parallel
		// simply set t, s large
		t_out = 1 / eps;
		s_out = 1 / eps;
		//// near-parallel: project w0 onto u x (small) or compute distance from p2 to line1
		//// fallback: distance from p2 to infinite line p1+tu
		//Eigen::Vector3d cross = u.cross(v);
		//double cross_norm2 = cross.squaredNorm();
		//if (cross_norm2 <= eps * eps) {
		//	// nearly parallel: use perpendicular distance from p2 to line1
		//	Eigen::Vector3d diff = p2 - p1;
		//	Eigen::Vector3d proj = u * (diff.dot(u) / a);
		//	Eigen::Vector3d perp = diff - proj;
		//	t_out = 0.0;
		//	s_out = 0.0;
		//	return perp.norm();
		//}
		//else {
		//	// numerical edge-case should not happen because denom small implies cross small
		//	t_out = s_out = 0.0;
		//	return (p1 - p2).norm();
		//}
	}
}

bool ContactModel::IsMeshClosed(const OpenPolyMesh& _mesh) const
{
	for (auto heh : _mesh.halfedges())
	{
		if (_mesh.is_boundary(heh))
			return false;
	}
	return true;
}
















// xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
// xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
// not used 
// xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
// xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx

//bool ContactModel::BuildPartMeshes_Old(vector<OpenPolyMesh>& _part_meshes, RenderElements* _render, vector<OpenPolyMesh>* _swept_meshes, bool _log_info) const
//{
//	if (is_closed_ == true)
//	{
//		Eigen::MatrixXd base_vertices;
//		Eigen::MatrixXi base_faces;
//		PolyMesh2Matrix(*base_surface_, base_vertices, base_faces);
//
//		if (_swept_meshes != nullptr)
//		{
//			_swept_meshes->clear();
//			_swept_meshes->resize(part_graph_->GetPartNum());
//		}
//		_part_meshes.resize(part_graph_->GetPartNum());
//		double large_radius = large_radius_;
//		for (int iPart = 0; iPart < part_graph_->GetPartNum(); iPart++)
//		{
//			SurfaceMesh part_contacts;// not used
//			vector<Eigen::Vector3d> polyline_chain;
//			vector<Eigen::Vector3d> vertex_offset_direction;
//			vector<double> upward_offsets;
//			vector<double> downward_offsets;
//			vector<bool> is_upward_collapsed;
//			vector<bool> is_downward_collapsed;
//			bool build_contact_success = BuildPartContacts_Old(iPart, part_contacts, polyline_chain, vertex_offset_direction,
//				upward_offsets, downward_offsets, is_upward_collapsed, is_downward_collapsed, _render, _log_info);
//			if (!build_contact_success)
//			{
//				if (_log_info)
//					cout << "ContactModel::BuildPartMeshes: failed to build contacts for part " << iPart << endl;
//				return false;
//			}
//
//			size_t N = polyline_chain.size();// number of vertices
//			// helpers for index wrap
//			auto idx_prev = [&](int i)->int {
//				if (i == 0) return is_part_closed_[iPart] ? (int)N - 1 : -1;
//				return i - 1;
//				};
//			auto idx_next = [&](int i)->int {
//				if (i == (int)N - 1) return is_part_closed_[iPart] ? 0 : -1;
//				return i + 1;
//				};
//
//			// top polylines extend outward away from origin, then merge to a point
//			// bottom polylines extend inward toward origin
//			OpenPolyMesh swept_mesh_plus;
//
//			// ========================================================================================================================
//			// 1. contact faces
//			// ========================================================================================================================
//
//			// We'll store vertex indices per original vertex and per direction to avoid duplications
//			vector<OpenPolyMesh::VertexHandle> up_vid(N);
//			vector<OpenPolyMesh::VertexHandle> down_vid(N);
//			vector<Eigen::Vector3d> p_up(N);
//			vector<Eigen::Vector3d> p_down(N);
//			for (int i = 0; i < (int)N; ++i) {
//				Eigen::Vector3d dir = vertex_offset_direction[i];
//				double dn = dir.norm();
//				Eigen::Vector3d dirn = dir.normalized();
//
//				p_up[i] = polyline_chain[i] - dirn * upward_offsets[i];
//				p_down[i] = polyline_chain[i] + dirn * downward_offsets[i];
//
//				if (!is_upward_collapsed[i])
//				{
//					up_vid[i] = swept_mesh_plus.add_vertex(OpenPolyMesh::Point(p_up[i][0], p_up[i][1], p_up[i][2]));
//				}
//
//				if (!is_downward_collapsed[i])
//				{
//					down_vid[i] = swept_mesh_plus.add_vertex(OpenPolyMesh::Point(p_down[i][0], p_down[i][1], p_down[i][2]));
//				}
//			}
//			// set the collapsed up_vid,down_vid to the next valid vertex to avoid invalid indices
//			for (int i = 0; i < (int)N; ++i) {
//				if (is_upward_collapsed[i]) {
//					// find next valid up_vid
//					int j = idx_next(i);
//					while (j != -1 && is_upward_collapsed[j]) {
//						j = idx_next(j);
//					}
//					if (j != -1) {
//						up_vid[i] = up_vid[j];
//					}
//				}
//				if (is_downward_collapsed[i]) {
//					// find next valid down_vid
//					int j = idx_next(i);
//					while (j != -1 && is_downward_collapsed[j]) {
//						j = idx_next(j);
//					}
//					if (j != -1) {
//						down_vid[i] = down_vid[j];
//					}
//				}
//			}
//
//			// Create triangles for each edge, both directions
//			for (int i = 0; i < (int)N; ++i) {
//				int j = idx_next(i);
//				if (j == -1) continue;
//
//				// quad: (di, dj, up_j, up_i) -> two triangles (di, dj, up_j) and (di, up_j, up_i)
//				auto di = down_vid[i];
//				auto dj = down_vid[j];
//				auto ui = up_vid[i];
//				auto uj = up_vid[j];
//				if (di != dj)
//				{
//					swept_mesh_plus.add_face(di, dj, uj);
//				}
//
//				if (ui != uj)
//				{
//					swept_mesh_plus.add_face(di, uj, ui);
//				}
//			}
//
//			// ========================================================================================================================
//			// 2. extending outward to a large radius and merging to a point
//			// ========================================================================================================================
//
//			// the upward extended points
//			vector<OpenPolyMesh::VertexHandle> extended_up_vid(N);
//			for (int i = 0; i < (int)N; ++i) {
//				if (!is_upward_collapsed[i]) {
//					Eigen::Vector3d dir = (p_up[i] - plane_center_).normalized();
//					Eigen::Vector3d p_ext_up = p_up[i] + dir * large_radius;// the line is along the direction from plane center to p_up[i]
//					extended_up_vid[i] = swept_mesh_plus.add_vertex(OpenPolyMesh::Point(p_ext_up[0], p_ext_up[1], p_ext_up[2]));
//				}
//			}
//			// set the collapsed extended_up_vid to the next valid vertex to avoid invalid indices
//			for (int i = 0; i < (int)N; ++i) {
//				if (is_upward_collapsed[i]) {
//					// find next valid extended_up_vid
//					int j = idx_next(i);
//					while (j != -1 && is_upward_collapsed[j]) {
//						j = idx_next(j);
//					}
//					if (j != -1) {
//						extended_up_vid[i] = extended_up_vid[j];
//					}
//				}
//			}
//
//			// Create triangles for each upward polyline edge
//			for (int i = 0; i < (int)N; ++i) {
//				int j = idx_next(i);
//				if (j == -1) continue;
//				// quad: (up_i, up_j, ext_up_j, ext_up_i) -> two triangles (up_i, up_j, ext_up_j) and (up_i, ext_up_j, ext_up_i)
//				auto ui = up_vid[i];
//				auto uj = up_vid[j];
//				auto eui = extended_up_vid[i];
//				auto euj = extended_up_vid[j];
//				if (ui != uj)
//				{
//					swept_mesh_plus.add_face(ui, uj, euj);
//				}
//				if (eui != euj)
//				{
//					swept_mesh_plus.add_face(ui, euj, eui);
//				}
//			}
//
//			// the merged point
//			const Eigen::Vector3d part_velocity = (*part_graph_->GetPartVelocityPointer())[iPart].normalized();
//			const Eigen::Vector3d merged_point = part_velocity * 1.5 * large_radius; // the merged point is along the part velocity direction
//			OpenPolyMesh::VertexHandle merged_vid = swept_mesh_plus.add_vertex(OpenPolyMesh::Point(merged_point[0], merged_point[1], merged_point[2]));
//
//			// create triangles connecting extended_up_vid to merged_vid
//			for (int i = 0; i < (int)N; ++i) {
//				int j = idx_next(i);
//				if (j == -1) continue;
//				// triangle: (ext_up_i, ext_up_j, merged)
//				auto eui = extended_up_vid[i];
//				auto euj = extended_up_vid[j];
//				if (eui != euj)
//				{
//					swept_mesh_plus.add_face(eui, euj, merged_vid);
//				}
//			}
//
//			// ========================================================================================================================
//			// 3. extending inward to a small sphere: center as plane center, radius = small_radius
//			// different from upward extension, it's like merging to different points on the small sphere
//			// ========================================================================================================================
//			// create triangles connecting down_vid to the merged point on the small sphere
//			const Eigen::Vector3d inward_merged_point = part_velocity * small_radius_ + plane_center_; // the merged point is along the part velocity direction
//			OpenPolyMesh::VertexHandle inward_merged_vid = swept_mesh_plus.add_vertex(OpenPolyMesh::Point(inward_merged_point[0], inward_merged_point[1], inward_merged_point[2]));
//			for (int i = 0; i < (int)N; ++i) {
//				int j = idx_next(i);
//				if (j == -1) continue;
//				// notice that triangle has one edge (down_j, down_i) reversed order to ensure correct normal direction
//				// triangle: (down_j, down_i, center)
//				auto di = down_vid[i];
//				auto dj = down_vid[j];
//				if (di != dj)
//				{
//					swept_mesh_plus.add_face(dj, di, inward_merged_vid);
//				}
//			}
//
//			if (_swept_meshes != nullptr)
//				_swept_meshes->at(iPart) = swept_mesh_plus;
//
//			// intersect with base surface to get final part mesh
//			meshhelp::MeshBoolean mesh_boolean;
//			Eigen::MatrixXd swept_mesh_plus_vertices;
//			Eigen::MatrixXi swept_mesh_plus_faces;
//			Eigen::MatrixXd part_vertices;
//			Eigen::MatrixXi part_faces;
//			PolyMesh2Matrix(swept_mesh_plus, swept_mesh_plus_vertices, swept_mesh_plus_faces);
//			mesh_boolean.MeshIntersect(base_vertices, base_faces,
//				swept_mesh_plus_vertices, swept_mesh_plus_faces, /*out*/ part_vertices, part_faces);
//			Matrix2PolyMesh(_part_meshes[iPart], part_vertices, part_faces);
//		}
//	}
//	else
//	{
//		cout << "@@@@@@@@@@@@@@@@@@@@@@@@@WARNING@@@@@@@@@@@@@@@@@@@@@@@@@ContactModel::BuildPartMeshes: open model not implemented yet." << endl;
//	}
//
//	//if (0)
//	//{
//	//	for (int iPart = 0; iPart < part_graph_->GetPartNum(); iPart++)
//	//	{
//	//		SurfaceMesh mesh;
//	//		OpenMesh2CgalMesh(*base_surface_, mesh);
//	//
//	//		SurfaceMesh part_contact_squares;
//	//		SurfaceMesh& cutter = part_contact_squares;
//	//		vector<SurfaceMesh> individual_contact_squares;
//	//		vector<int> squares_index;
//	//		BuildPartContactSquares(iPart, part_contact_squares, individual_contact_squares, squares_index);
//	//
//	//		// 1) annotate cutter faces with square ids
//	//		auto fid_map = part_contact_squares.add_property_map<face_descriptor, int>("f:square_id", -1).first;
//	//		std::vector<face_descriptor> faces_vec;
//	//		faces_vec.reserve(num_faces(part_contact_squares));
//	//		for (face_descriptor f : part_contact_squares.faces()) faces_vec.push_back(f);
//	//		// assume squares_index.size() == faces_vec.size()
//	//		for (std::size_t i = 0; i < faces_vec.size() && i < squares_index.size(); ++i) {
//	//			fid_map[faces_vec[i]] = squares_index[i];
//	//		}
//	//
//	//		// TODO
//	//
//	//		// 2) corefine and obtain edge maps
//	//		std::unordered_map<boost::graph_traits<SurfaceMesh>::edge_descriptor, bool> mesh_edge_map;
//	//		std::unordered_map<boost::graph_traits<SurfaceMesh>::edge_descriptor, bool> cutter_edge_map;
//	//		corefine_and_get_edge_maps(mesh, cutter, mesh_edge_map, cutter_edge_map);
//	//
//	//		// 3) extract all constrained polylines on mesh
//	//		auto polylines = extract_polylines_from_mesh_edge_map(mesh, mesh_edge_map);
//	//
//	//		// 4) pick a closed polygon (first closed one; fallback to first polyline)
//	//		std::vector<boost::graph_traits<SurfaceMesh>::vertex_descriptor> polygon;
//	//		if (!pick_closed_polygon(polylines, polygon)) {
//	//			std::cerr << "No closed polygon found among constrained-edge polylines\n";
//	//			return EXIT_FAILURE;
//	//		}
//	//
//	//		// 5) build cutter edge geometric lookup
//	//		std::unordered_map<std::string, std::pair<boost::graph_traits<SurfaceMesh>::edge_descriptor, int>> cutter_lookup;
//	//		build_cutter_edge_lookup(cutter, mesh, cutter_lookup);
//	//
//	//		// 6) map polygon edges to square ids
//	//		auto polygon_edge_square_ids = map_polygon_edges_to_square_ids(mesh, cutter, polygon, cutter_lookup);
//	//
//	//		// 7) compute first_edge per square using the squares sequence provided
//	//		// construct squares sequence from unique squares_index order
//	//		std::vector<int> squares_sequence;
//	//		{
//	//			std::unordered_set<int> seen;
//	//			for (int id : squares_index) {
//	//				if (seen.insert(id).second) squares_sequence.push_back(id);
//	//			}
//	//		}
//	//		auto first_edge = compute_first_edge_per_square(polygon_edge_square_ids, squares_sequence);
//	//
//	//		// 8) extract enclosed faces (the face group inside the picked polygon)
//	//		auto enclosed_faces = extract_enclosed_faces(mesh, polygon);
//	//
//	//		// 9) build bowl mesh
//	//		SurfaceMesh bowl;
//	//		//build_bowl_mesh(mesh, polygon, polygon_edge_square_ids, enclosed_faces, square_down_dirs, bowl);
//	//
//	//		//// 10) write result
//	//		//if (!CGAL::IO::write_polygon_mesh("bowl.off", bowl)) {
//	//		//	std::cerr << "Failed to write bowl.off\n";
//	//		//	return EXIT_FAILURE;
//	//		//}
//	//
//	//		std::cout << "Success: bowl.off written. Polygon size: " << polygon.size()
//	//			<< " first_edge entries: " << first_edge.size() << "\n";
//	//
//	//	}
//	//}
//	return true;
//}

//bool ContactModel::BuildPartContacts_Old(int _part_id, SurfaceMesh& _part_contacts,
//	vector<Eigen::Vector3d>& _polyline_chain,
//	vector<Eigen::Vector3d>& _vertex_offset_direction,
//	vector<double>& _upward_offsets, vector<double>& _downward_offsets, vector<bool>& _is_upward_collapsed,
//	vector<bool>& _is_downward_collapsed,
//	RenderElements* _render, bool _log_info) const
//{
//	double max_offset = offset_distance_;
//
//	const vector<std::pair<int, bool>>& part_boundary = part_boundary_[_part_id];
//	// build one polyline from the polylines in part_boundary
//	vector<Eigen::Vector3d>& polyline_chain = _polyline_chain;
//	vector<Eigen::Vector3d>& vertex_offset_direction = _vertex_offset_direction;
//	//cout << "Building part contacts for part " << _part_id << " with " << part_boundary.size() << " polylines." << endl;
//	//cout << "polyline id and orientation: " << endl;
//	//cout << "[ ";
//	//for (int iPoly = 0; iPoly < part_boundary.size(); iPoly++)
//	//{
//	//	cout << "(" << part_boundary[iPoly].first << ", " << part_boundary[iPoly].second << ") ";
//	//}
//	//cout << "]" << endl;
//	vector<bool> edge_parallel;
//	for (int iPoly = 0; iPoly < part_boundary.size(); iPoly++)
//	{
//		const ContactPolyline& contact_polyline = contact_polyline_[part_boundary[iPoly].first];
//
//		// gather points 
//
//		vector<bool> edge_parallel_local;// size = 2 * contact_polyline.num_key_ + 1
//		vector<Eigen::Vector3d> polyline_points;// size = 2 * contact_polyline.num_key_ + 2
//		// start point
//		polyline_points.push_back(*contact_polyline.start_position_);
//		edge_parallel_local.push_back(false);// from the start point to the first key point, not parallel to edge
//		// key points
//		for (int iKey = 0; iKey < contact_polyline.num_key_; iKey++)
//		{
//			polyline_points.push_back(contact_polyline.key_lines_[iKey][0]);
//			polyline_points.push_back(contact_polyline.key_lines_[iKey][1]);
//			edge_parallel_local.push_back(true);// from key point start to key point end, parallel to edge
//			edge_parallel_local.push_back(false);// from key point end to next key point start or to the end, not parallel to edge
//		}
//		// end point
//		polyline_points.push_back(*contact_polyline.end_position_);
//
//		vector<Eigen::Vector3d> vertex_offset = contact_polyline.vertex_offset_directions_;
//		if (part_boundary[iPoly].second == false)
//		{
//			// reverse the polyline points and offset directions
//			std::reverse(polyline_points.begin(), polyline_points.end());
//			std::reverse(vertex_offset.begin(), vertex_offset.end());
//			// because edge_parallel_local is symmetric, reverse it is same as not reversing
//			// by the way, it may not be simply a reverse if it is not symmetric
//		}
//
//
//		// add to polygon
//
//		// polylines, skip the last point to avoid duplication
//		for (size_t i = 0; i < polyline_points.size() - 1; i++)
//		{
//			polyline_chain.push_back(polyline_points[i]);
//			vertex_offset_direction.push_back(vertex_offset[i]);
//			edge_parallel.push_back(edge_parallel_local[i]);
//		}
//		if (!is_part_closed_[_part_id] && iPoly == part_boundary.size() - 1)
//		{
//			// last polyline of a open part, add last point
//			polyline_chain.push_back(polyline_points.back());
//			vertex_offset_direction.push_back(vertex_offset.back());
//			// no need to add edge_parallel for the last point becasue no edge starts from it
//		}
//
//		//if (iPoly == 0)
//		//{
//		//	// first polyline, add first point
//		//	polyline_chain.push_back(polyline_points[0]);
//		//	vertex_offset_direction.push_back(vertex_offset[0]);
//		//}
//		//// other polylines, skip the first point to avoid duplication
//		//for (size_t i = 1; i < polyline_points.size(); i++)
//		//{
//		//	polyline_chain.push_back(polyline_points[i]);
//		//	vertex_offset_direction.push_back(vertex_offset[i]);
//		//}
//		//if (is_part_closed_[_part_id] && iPoly == part_boundary.size() - 1)
//		//{
//		//	// last polyline of a closed part, remove the duplicated last point
//		//	polyline_chain.pop_back();
//		//	vertex_offset_direction.pop_back();
//		//}
//	}
//	if (!is_part_closed_[_part_id])
//	{
//		assert(edge_parallel.size() == polyline_chain.size() - 1);
//	}
//	else
//	{
//		assert(edge_parallel.size() == polyline_chain.size());
//	}
//	if (_render != nullptr && 0)
//	{
//		// render the polyline_chain
//		for (int iPoint = 0; iPoint < polyline_chain.size() - 1; iPoint++)
//		{
//			_render->AddEdge(polyline_chain[iPoint], polyline_chain[iPoint + 1], Eigen::Vector3d(1, 0, 0));
//		}
//		if (is_part_closed_[_part_id])
//		{
//			_render->AddEdge(polyline_chain.back(), polyline_chain[0], Eigen::Vector3d(1, 0, 0));
//		}
//		// render offset directions
//		for (int iPoint = 0; iPoint < polyline_chain.size(); iPoint++)
//		{
//			_render->AddEdge(polyline_chain[iPoint], polyline_chain[iPoint] + 0.1 * vertex_offset_direction[iPoint], Eigen::Vector3d(0, 1, 0));
//		}
//
//	}
//
//	bool success = false;
//	if (1)
//	{
//		// adaptively adjust offsets until OffsetPolylines succeeds
//		double lower_bound = 0.0;
//		double upper_bound = max_offset;
//		double current_offset = max_offset;
//		int max_iters = 3;
//		for (int iter = 0; iter < max_iters; iter++)
//		{
//			SurfaceMesh temp_part_contacts;
//			bool local_success = OffsetPolylines(polyline_chain, is_part_closed_[_part_id], vertex_offset_direction, edge_parallel, temp_part_contacts,
//				_upward_offsets, _downward_offsets, _is_upward_collapsed, _is_downward_collapsed, current_offset, _render);
//			if (local_success)
//			{
//				success = true;
//				if (current_offset >= max_offset - 1e-6)
//				{
//					// already at max, done
//					_part_contacts = temp_part_contacts;
//					break;
//				}
//
//				_part_contacts = temp_part_contacts;
//
//				// increase current_offset for next time
//				lower_bound = current_offset;
//			}
//			else
//			{
//				// decrease current_offset for next time
//				upper_bound = current_offset;
//			}
//			current_offset = 0.5 * (lower_bound + upper_bound);
//
//		}
//		if (_log_info)
//			cout << "Part " << _part_id << "max offset set as = " << max_offset << ", offset adjustment: final offset = " << current_offset << ", success = " << success << endl;
//	}
//	else
//	{
//		success = OffsetPolylines(polyline_chain, is_part_closed_[_part_id], vertex_offset_direction, edge_parallel, _part_contacts,
//			_upward_offsets, _downward_offsets, _is_upward_collapsed, _is_downward_collapsed, max_offset/*, _render*/);
//	}
//
//	//if (!upward_id.empty())
//	//{
//	//	cout << "Part " << _part_id << " upward id : ";
//	//	for (size_t i = 0; i < upward_id.size(); i++)
//	//	{
//	//		cout << upward_id[i] << " ";
//	//	}
//	//	cout << endl;
//	//}
//	//if (!downward_id.empty())
//	//{
//	//	cout << "Part " << _part_id << " downward id : ";
//	//	for (size_t i = 0; i < downward_id.size(); i++)
//	//	{
//	//		cout << downward_id[i] << " ";
//	//	}
//	//	cout << endl;
//	//}
//
//	if (!success)
//	{
//		if (_log_info)
//			cout << "WARNING!!!!!!!!!!! ContactModel::BuildPartContacts: OffsetPolylines failed for part " << _part_id << endl;
//		return false;
//	}
//
//	return true;
//}
//
//void ContactModel::BuildAllContactMeshes(vector<OpenPolyMesh>& _contact_meshes, RenderElements* _render) const
//{
//	_contact_meshes.clear();
//	_contact_meshes.resize(contact_polyline_.size());
//	for (size_t i = 0; i < contact_polyline_.size(); i++)
//	{
//		BuildContactMesh(contact_polyline_[i], _contact_meshes[i], _render);
//	}
//}
//
//void ContactModel::BuildContactMesh(const ContactPolyline& _contact_polyline, OpenPolyMesh& _contact_mesh, RenderElements* _render) const
//{
//	vector<Eigen::Vector3d> polyline_points;
//	// start point
//	polyline_points.push_back(*_contact_polyline.start_position_);
//	// key points
//	for (int iKey = 0; iKey < _contact_polyline.num_key_; iKey++)
//	{
//		polyline_points.push_back(_contact_polyline.key_lines_[iKey][0]);
//		polyline_points.push_back(_contact_polyline.key_lines_[iKey][1]);
//	}
//	// end point
//	polyline_points.push_back(*_contact_polyline.end_position_);
//
//	// offset points
//	vector<Eigen::Vector3d> down_offset_points;
//	down_offset_points.push_back(*_contact_polyline.start_position_ + _contact_polyline.vertex_offset_directions_[0] * _contact_polyline.key_contacts_[0].l_down_);
//	for (int iKey = 0; iKey < _contact_polyline.num_key_; iKey++)
//	{
//		Eigen::Vector3d offset_point0 = polyline_points[2 * iKey + 1] + _contact_polyline.vertex_offset_directions_[2 * iKey + 1] * _contact_polyline.key_contacts_[iKey].l_down_;
//		down_offset_points.push_back(offset_point0);
//		Eigen::Vector3d offset_point1 = polyline_points[2 * iKey + 2] + _contact_polyline.vertex_offset_directions_[2 * iKey + 2] * _contact_polyline.key_contacts_[iKey].l_down_;
//		down_offset_points.push_back(offset_point1);
//	}
//	down_offset_points.push_back(*_contact_polyline.end_position_ + _contact_polyline.vertex_offset_directions_.back() * _contact_polyline.key_contacts_.back().l_down_);
//
//	vector<Eigen::Vector3d> up_offset_points;
//	up_offset_points.push_back(*_contact_polyline.start_position_ - _contact_polyline.vertex_offset_directions_[0] * _contact_polyline.key_contacts_[0].l_up_);
//	for (int iKey = 0; iKey < _contact_polyline.num_key_; iKey++)
//	{
//		Eigen::Vector3d offset_point0 = polyline_points[2 * iKey + 1] - _contact_polyline.vertex_offset_directions_[2 * iKey + 1] * _contact_polyline.key_contacts_[iKey].l_up_;
//		up_offset_points.push_back(offset_point0);
//		Eigen::Vector3d offset_point1 = polyline_points[2 * iKey + 2] - _contact_polyline.vertex_offset_directions_[2 * iKey + 2] * _contact_polyline.key_contacts_[iKey].l_up_;
//		up_offset_points.push_back(offset_point1);
//	}
//	up_offset_points.push_back(*_contact_polyline.end_position_ - _contact_polyline.vertex_offset_directions_.back() * _contact_polyline.key_contacts_.back().l_up_);
//
//	// TODO check ray intersections
//
//	// build mesh
//	_contact_mesh.clear();
//	vector<OpenMesh::VertexHandle> down_offset_vhs, up_offset_vhs;
//	//for (size_t i = 0; i < polyline_points.size(); i++)
//	//{
//	//	OpenMesh::VertexHandle vh = _contact_mesh.add_vertex(OpenMesh::Vec3f(polyline_points[i][0], polyline_points[i][1], polyline_points[i][2]));
//	//	polyline_vhs.push_back(vh);
//	//}
//	for (size_t i = 0; i < down_offset_points.size(); i++)
//	{
//		OpenMesh::VertexHandle vh = _contact_mesh.add_vertex(OpenMesh::Vec3f(down_offset_points[i][0], down_offset_points[i][1], down_offset_points[i][2]));
//		down_offset_vhs.push_back(vh);
//	}
//	for (size_t i = 0; i < up_offset_points.size(); i++)
//	{
//		OpenMesh::VertexHandle vh = _contact_mesh.add_vertex(OpenMesh::Vec3f(up_offset_points[i][0], up_offset_points[i][1], up_offset_points[i][2]));
//		up_offset_vhs.push_back(vh);
//	}
//	// faces
//	for (int i = 0; i < 2 * _contact_polyline.num_key_ + 1; i++)
//	{
//		vector<OpenMesh::VertexHandle> face_vhs{ down_offset_vhs[i], down_offset_vhs[i + 1], up_offset_vhs[i + 1], up_offset_vhs[i] };
//		_contact_mesh.add_face(face_vhs);
//	}
//
//	if (_render != nullptr)
//	{
//		// add plane normal in red
//		for (int iPlane = 0; iPlane < _contact_polyline.plane_normals_.size(); ++iPlane)
//		{
//			Eigen::Vector3d plane_normal = _contact_polyline.plane_normals_[iPlane];
//			int edge_index = iPlane;
//			Eigen::Vector3d edge_center = polyline_points[edge_index] + 0.5 * (polyline_points[edge_index + 1] - polyline_points[edge_index]);
//			_render->AddEdge(edge_center, edge_center + 0.1 * plane_normal, Eigen::Vector3d(1, 0, 0));
//		}
//		// add offset directions in yellow
//		for (int iDir = 0; iDir < _contact_polyline.offset_directions_.size(); ++iDir)
//		{
//			Eigen::Vector3d dir = _contact_polyline.offset_directions_[iDir];
//			Eigen::Vector3d edge_center = polyline_points[iDir] + 0.5 * (polyline_points[iDir + 1] - polyline_points[iDir]);
//
//			_render->AddEdge(edge_center, edge_center + 0.1 * dir, Eigen::Vector3d(1, 1, 0));
//		}
//
//		// add polyline points and edges in red
//		for (size_t i = 0; i < polyline_points.size(); i++)
//		{
//			_render->AddPoint(polyline_points[i], Eigen::Vector3d(1, 0, 0));
//			if (i < polyline_points.size() - 1)
//			{
//				_render->AddEdge(polyline_points[i], polyline_points[i + 1], Eigen::Vector3d(1, 0, 0));
//			}
//		}
//		// add down offset points and edges in blue
//		for (size_t i = 0; i < down_offset_points.size(); i++)
//		{
//			_render->AddPoint(down_offset_points[i], Eigen::Vector3d(0, 0, 1));
//			if (i < down_offset_points.size() - 1)
//			{
//				_render->AddEdge(down_offset_points[i], down_offset_points[i + 1], Eigen::Vector3d(0, 0, 1));
//			}
//		}
//		// add up offset points and edges in green
//		for (size_t i = 0; i < up_offset_points.size(); i++)
//		{
//			_render->AddPoint(up_offset_points[i], Eigen::Vector3d(0, 1, 0));
//			if (i < up_offset_points.size() - 1)
//			{
//				_render->AddEdge(up_offset_points[i], up_offset_points[i + 1], Eigen::Vector3d(0, 1, 0));
//			}
//		}
//		// add vertex offset directions in yellow
//		// start point
//		_render->AddEdge(*_contact_polyline.start_position_, *_contact_polyline.start_position_ + 0.1 * _contact_polyline.vertex_offset_directions_[0], Eigen::Vector3d(1, 1, 0));
//		// key points
//		for (int iKey = 0; iKey < _contact_polyline.num_key_; iKey++)
//		{
//			_render->AddEdge(_contact_polyline.key_lines_[iKey][0], _contact_polyline.key_lines_[iKey][0] + 0.1 * _contact_polyline.vertex_offset_directions_[2 * iKey + 1], Eigen::Vector3d(1, 1, 0));
//			_render->AddEdge(_contact_polyline.key_lines_[iKey][1], _contact_polyline.key_lines_[iKey][1] + 0.1 * _contact_polyline.vertex_offset_directions_[2 * iKey + 2], Eigen::Vector3d(1, 1, 0));
//		}
//		// end point
//		_render->AddEdge(*_contact_polyline.end_position_, *_contact_polyline.end_position_ + 0.1 * _contact_polyline.vertex_offset_directions_.back(), Eigen::Vector3d(1, 1, 0));
//
//	}
//}
//
//void ContactModel::BuildPartContactSquares(int _part_id, SurfaceMesh& _part_contact_squares, vector<SurfaceMesh>& _individual_contact_squares, vector<int>& square_ids) const
//{
//	_part_contact_squares.clear();
//	_individual_contact_squares.clear();
//	square_ids.clear();
//	const vector<std::pair<int, bool>>& part_boundary = part_boundary_[_part_id];
//
//	vector<vertex_descriptor> up_offset_junction_points;
//	vector<vertex_descriptor> down_offset_junction_points;
//	_individual_contact_squares.resize(part_boundary.size());
//	int count_square_id = 0;
//	for (int iPoly = 0; iPoly < part_boundary.size(); iPoly++)
//	{
//		const ContactPolyline& contact_polyline = contact_polyline_[part_boundary[iPoly].first];
//
//		// ========================================================================================
//		// 1. gather points 
//		// ========================================================================================
//
//		vector<Eigen::Vector3d> polyline_points;
//		// start point
//		polyline_points.push_back(*contact_polyline.start_position_);
//		// key points
//		for (int iKey = 0; iKey < contact_polyline.num_key_; iKey++)
//		{
//			polyline_points.push_back(contact_polyline.key_lines_[iKey][0]);
//			polyline_points.push_back(contact_polyline.key_lines_[iKey][1]);
//		}
//		// end point
//		polyline_points.push_back(*contact_polyline.end_position_);
//
//		// offset points
//		vector<Eigen::Vector3d> down_offset_points;
//		down_offset_points.push_back(*contact_polyline.start_position_ + contact_polyline.vertex_offset_directions_[0] * contact_polyline.key_contacts_[0].l_down_);
//		for (int iKey = 0; iKey < contact_polyline.num_key_; iKey++)
//		{
//			Eigen::Vector3d offset_point0 = polyline_points[2 * iKey + 1] + contact_polyline.vertex_offset_directions_[2 * iKey + 1] * contact_polyline.key_contacts_[iKey].l_down_;
//			down_offset_points.push_back(offset_point0);
//			Eigen::Vector3d offset_point1 = polyline_points[2 * iKey + 2] + contact_polyline.vertex_offset_directions_[2 * iKey + 2] * contact_polyline.key_contacts_[iKey].l_down_;
//			down_offset_points.push_back(offset_point1);
//		}
//		down_offset_points.push_back(*contact_polyline.end_position_ + contact_polyline.vertex_offset_directions_.back() * contact_polyline.key_contacts_.back().l_down_);
//
//		vector<Eigen::Vector3d> up_offset_points;
//		up_offset_points.push_back(*contact_polyline.start_position_ - contact_polyline.vertex_offset_directions_[0] * contact_polyline.key_contacts_[0].l_up_);
//		for (int iKey = 0; iKey < contact_polyline.num_key_; iKey++)
//		{
//			Eigen::Vector3d offset_point0 = polyline_points[2 * iKey + 1] - contact_polyline.vertex_offset_directions_[2 * iKey + 1] * contact_polyline.key_contacts_[iKey].l_up_;
//			up_offset_points.push_back(offset_point0);
//			Eigen::Vector3d offset_point1 = polyline_points[2 * iKey + 2] - contact_polyline.vertex_offset_directions_[2 * iKey + 2] * contact_polyline.key_contacts_[iKey].l_up_;
//			up_offset_points.push_back(offset_point1);
//		}
//		up_offset_points.push_back(*contact_polyline.end_position_ - contact_polyline.vertex_offset_directions_.back() * contact_polyline.key_contacts_.back().l_up_);
//
//		if (part_boundary[iPoly].second == false)
//		{
//			// reverse the order
//			// note that polyline_points is not reversed here
//			std::reverse(down_offset_points.begin(), down_offset_points.end());
//			std::reverse(up_offset_points.begin(), up_offset_points.end());
//		}
//
//		// ========================================================================================
//		// 2. build local single square mesh
//		// ========================================================================================
//
//
//		vector<vertex_descriptor> local_down_offset_vhs, local_up_offset_vhs;
//		for (size_t i = 0; i < down_offset_points.size(); i++)
//		{
//			auto vh = _individual_contact_squares[iPoly].add_vertex(Kernel::Point_3(down_offset_points[i][0], down_offset_points[i][1], down_offset_points[i][2]));
//			local_down_offset_vhs.push_back(vh);
//		}
//		for (size_t i = 0; i < up_offset_points.size(); i++)
//		{
//			auto vh = _individual_contact_squares[iPoly].add_vertex(Kernel::Point_3(up_offset_points[i][0], up_offset_points[i][1], up_offset_points[i][2]));
//			local_up_offset_vhs.push_back(vh);
//		}
//		// faces
//		for (int i = 0; i < 2 * contact_polyline.num_key_ + 1; i++)
//		{
//			vector<vertex_descriptor> face_vhs1{ local_down_offset_vhs[i], local_down_offset_vhs[i + 1], local_up_offset_vhs[i + 1] };
//			vector<vertex_descriptor> face_vhs2{ local_up_offset_vhs[i + 1], local_up_offset_vhs[i], local_down_offset_vhs[i] };
//			_individual_contact_squares[iPoly].add_face(face_vhs1);
//			_individual_contact_squares[iPoly].add_face(face_vhs2);
//		}
//
//		// ========================================================================================
//		// 3. build global square mesh
//		// ========================================================================================
//
//		if (iPoly == 0)
//		{
//			// add first point
//			auto vh = _part_contact_squares.add_vertex(Kernel::Point_3(up_offset_points[0][0], up_offset_points[0][1], up_offset_points[0][2]));
//			up_offset_junction_points.push_back(vh);
//			auto vh_down = _part_contact_squares.add_vertex(Kernel::Point_3(down_offset_points[0][0], down_offset_points[0][1], down_offset_points[0][2]));
//			down_offset_junction_points.push_back(vh_down);
//		}
//		if (iPoly != part_boundary.size() - 1)
//		{
//			// add end point
//			auto vh = _part_contact_squares.add_vertex(Kernel::Point_3(up_offset_points.back()[0], up_offset_points.back()[1], up_offset_points.back()[2]));
//			up_offset_junction_points.push_back(vh);
//			auto vh_down = _part_contact_squares.add_vertex(Kernel::Point_3(down_offset_points.back()[0], down_offset_points.back()[1], down_offset_points.back()[2]));
//			down_offset_junction_points.push_back(vh_down);
//		}
//
//		vector<vertex_descriptor> global_down_offset_vhs, global_up_offset_vhs;
//		global_down_offset_vhs.push_back(down_offset_junction_points[iPoly]);
//		for (size_t i = 1; i < down_offset_points.size() - 1; i++)
//		{
//			auto vh = _part_contact_squares.add_vertex(Kernel::Point_3(down_offset_points[i][0], down_offset_points[i][1], down_offset_points[i][2]));
//			global_down_offset_vhs.push_back(vh);
//		}
//		global_down_offset_vhs.push_back(down_offset_junction_points[(iPoly + 1) % part_boundary.size()]);
//		global_up_offset_vhs.push_back(up_offset_junction_points[iPoly]);
//		for (size_t i = 1; i < up_offset_points.size() - 1; i++)
//		{
//			auto vh = _part_contact_squares.add_vertex(Kernel::Point_3(up_offset_points[i][0], up_offset_points[i][1], up_offset_points[i][2]));
//			global_up_offset_vhs.push_back(vh);
//		}
//		global_up_offset_vhs.push_back(up_offset_junction_points[(iPoly + 1) % part_boundary.size()]);
//		// faces
//		for (int i = 0; i < 2 * contact_polyline.num_key_ + 1; i++)
//		{
//			// build two faces for each square
//			vector<vertex_descriptor> face_vhs1{ global_down_offset_vhs[i], global_down_offset_vhs[i + 1], global_up_offset_vhs[i + 1] };
//			vector<vertex_descriptor> face_vhs2{ global_up_offset_vhs[i + 1], global_up_offset_vhs[i], global_down_offset_vhs[i] };
//			auto f1 = _part_contact_squares.add_face(face_vhs1);
//			auto f2 = _part_contact_squares.add_face(face_vhs2);
//
//			square_ids.push_back(count_square_id);
//			square_ids.push_back(count_square_id);
//			count_square_id++;
//
//			if (static_cast<unsigned int>(f1) != square_ids.size() - 2 || static_cast<unsigned int>(f2) != square_ids.size() - 1)
//			{
//				cout << "!!!!!!!!!!!!!!!!!!!ERROR!!!!!!!!!!! ContactModel::BuildPartContactSquares: face handle does not match square id!" << endl;
//			}
//		}
//	}
//}

//bool ContactModel::OffsetPolylines(const vector<Eigen::Vector3d>& _polyline, bool _is_closed, const vector<Eigen::Vector3d>& _vertex_offset_direction,
//	vector<bool> edge_parallel_, SurfaceMesh& _contact_sequence_mesh,
//	vector<double>& _upward_offsets, vector<double>& _downward_offsets,
//	vector<bool>& _is_upward_collapsed, vector<bool>& _is_downward_collapsed, double _max_offset, RenderElements* _render, bool _test_intersection) const
//{
//	const double THRESH = _max_offset;
//	const double EPS = 1e-12;
//
//	size_t N = _polyline.size();// number of vertices
//	if (N == 0) return false;
//	if (_vertex_offset_direction.size() != N) return false;
//
//	// helpers for index wrap
//	auto idx_prev = [&](int i)->int {
//		if (i == 0) return _is_closed ? (int)N - 1 : -1;
//		return i - 1;
//		};
//	auto idx_next = [&](int i)->int {
//		if (i == (int)N - 1) return _is_closed ? 0 : -1;
//		return i + 1;
//		};
//
//	// Build per-vertex lines (intersection of two planes)
//	vector<Kernel::Line_3> L(N);// L[i]: line at vertex i
//	for (int i = 0; i < (int)N; ++i) {
//		Eigen::Vector3d dir = _vertex_offset_direction[i];
//		Eigen::Vector3d dirn = dir.normalized();
//		Kernel::Point_3 cPi = to_cgal_pt(_polyline[i]);
//		Kernel::Point_3 cPiDir = to_cgal_pt(_polyline[i] + dirn);
//		L[i] = Kernel::Line_3(cPi, cPiDir);
//
//	}
//
//	// For each vertex compute upward and downward offset candidates by intersecting L[i] with neighbors' lines
//	// i.e. fill _upward_offsets and _downward_offsets
//	_upward_offsets.assign(N, THRESH);
//	_downward_offsets.assign(N, THRESH);
//	for (int i = 0; i < (int)N; ++i) {
//		//if (!have_line[i]) { _upward_offsets[i] = THRESH; _downward_offsets[i] = THRESH; continue; }
//		int ip = idx_prev(i);
//		int in = idx_next(i);
//
//		vector<double> cands_up;// upward offset candidates; max size = 2
//		vector<double> cands_down;// downward offset candidates; max size = 2
//
//		// Evaluate intersection with line k and collect offset candidates
//		// k can be ip or in
//		// if intersection exists, compute t along vertex offset direction
//		// if t > 0, it's a downward offset candidate
//		// if t < 0, it's an upward offset candidate
//		auto eval_with = [&](int k) {
//			if (k == -1) return;
//
//			// extract line i and line k as point + direction (Eigen)
//			Eigen::Vector3d p1 = to_eigen(L[i].point());
//			Eigen::Vector3d u = to_eigen_vector(L[i].to_vector());// direction vector
//			Eigen::Vector3d p2 = to_eigen(L[k].point());
//			Eigen::Vector3d v = to_eigen_vector(L[k].to_vector());// direction vector
//
//			// normalize directions if nonzero (keeps scale for t/s consistent)
//			double un = u.norm();
//			double vn = v.norm();
//			if (un < EPS || vn < EPS) return;
//			u /= un;
//			v /= vn;
//
//			// tolerance for the linear solve and distance test
//			double SOLVE_EPS = 1e-12;
//			double DIST_EPS = 1e-6; // adjust based on scene scale if needed
//
//			double t_param = 0.0, s_param = 0.0;
//			double dist = line_line_closest_points(p1, u, p2, v, SOLVE_EPS, t_param, s_param);
//
//			if (dist <= DIST_EPS) {
//				// compute midpoint of the closest pair as the intersection approximation
//				Eigen::Vector3d cp1 = p1 + u * t_param;
//				Eigen::Vector3d cp2 = p2 + v * s_param;
//				Eigen::Vector3d p = 0.5 * (cp1 + cp2);
//
//				Eigen::Vector3d Pi = _polyline[i];
//				Eigen::Vector3d dir = _vertex_offset_direction[i];
//				if (dir.squaredNorm() < EPS) return;
//				Eigen::Vector3d dirn = dir.normalized();
//				double t = (p - Pi).dot(dirn);
//				if (t > EPS) cands_down.push_back(std::abs(t));
//				else if (t < -EPS) cands_up.push_back(std::abs(t));
//			}
//			// otherwise treat as no intersection (too far / skew)
//			};
//
//		// this finds candidates from both neighbors; i.e. fill cands_up and cands_down
//		if (ip != -1) eval_with(ip);
//		if (in != -1) eval_with(in);
//
//		if (!cands_up.empty()) {
//			double mm = cands_up[0];
//			for (double v : cands_up) if (v < mm) mm = v;
//			_upward_offsets[i] = std::min(mm, THRESH);
//		}
//		else {
//			_upward_offsets[i] = THRESH;
//		}
//
//		if (!cands_down.empty()) {
//			double mm = cands_down[0];
//			for (double v : cands_down) if (v < mm) mm = v;
//			_downward_offsets[i] = std::min(mm, THRESH);
//		}
//		else {
//			_downward_offsets[i] = THRESH;
//		}
//	}
//	// when edge_parallel_ is true, find the required offset ratio of the two end vertices, and adjust offsets accordingly
//	if (edge_parallel_.size() != 0)
//	{
//		for (int i = 0; i < (int)N; ++i) {
//			int j = idx_next(i);
//			if (j == -1) continue;
//			if (edge_parallel_[i]) {
//				// compute the required offset ratio
//				// the vertical portion of the offset direction should be the same after balancing with the ratios
//				Eigen::Vector3d edge_vecn = (_polyline[j] - _polyline[i]).normalized();
//				Eigen::Vector3d dir_i = _vertex_offset_direction[i].normalized();
//				Eigen::Vector3d dir_j = _vertex_offset_direction[j].normalized();
//				Eigen::Vector3d vi = dir_i - dir_i.dot(edge_vecn) * edge_vecn;
//				Eigen::Vector3d vj = dir_j - dir_j.dot(edge_vecn) * edge_vecn;
//				double vi_n = vi.norm();
//				double vj_n = vj.norm();
//				if (vi_n < EPS || vj_n < EPS) {
//					// cannot determine ratio, skip
//					continue;
//				}
//				double required_ratio = vi_n / vj_n;// upward_offsets[j] / upward_offsets[i] should be this ratio
//				// adjust upward offsets to the smaller one
//				double current_ratio_up = _upward_offsets[j] / _upward_offsets[i];
//				if (current_ratio_up > required_ratio) {
//					// adjust upward_offsets[j] downward
//					_upward_offsets[j] = _upward_offsets[i] * required_ratio;
//				}
//				else {
//					// adjust upward_offsets[i] downward
//					_upward_offsets[i] = _upward_offsets[j] / required_ratio;
//				}
//				// adjust downward offsets
//				double current_ratio_down = _downward_offsets[j] / _downward_offsets[i];
//				if (current_ratio_down > required_ratio) {
//					// adjust downward_offsets[j] downward
//					_downward_offsets[j] = _downward_offsets[i] * required_ratio;
//				}
//				else {
//					// adjust downward_offsets[i] downward
//					_downward_offsets[i] = _downward_offsets[j] / required_ratio;
//				}
//
//			}
//		}
//	}
//
//	// Detect collapsed edges and record indices
//	// constants (tune to your scene scale)
//	const double ABS_COLLAPSE_EPS = 1e-12;
//	const double REL_COLLAPSE_EPS = 1e-9;
//	const double DIR_ZERO_EPS = 1e-12;
//	_is_upward_collapsed.assign(N, false);// edge starting at i is collapsed upward
//	_is_downward_collapsed.assign(N, false);// edge starting at i is collapsed downward
//	for (int i = 0; i < (int)N; ++i) {
//		int j = idx_next(i);
//		if (j == -1) continue;
//
//		// original edge length
//		double edge_len = (_polyline[j] - _polyline[i]).norm();
//		double collapse_eps = std::max(ABS_COLLAPSE_EPS, edge_len * REL_COLLAPSE_EPS);
//
//		// normalized directions (safe when direction is nearly zero)
//		Eigen::Vector3d di = _vertex_offset_direction[i];
//		Eigen::Vector3d dj = _vertex_offset_direction[j];
//
//		Eigen::Vector3d diri = (di.squaredNorm() <= DIR_ZERO_EPS) ? Eigen::Vector3d::Zero() : di.normalized();
//		Eigen::Vector3d dirj = (dj.squaredNorm() <= DIR_ZERO_EPS) ? Eigen::Vector3d::Zero() : dj.normalized();
//
//		// compute offset points for upward (opposite to vertex direction)
//		Eigen::Vector3d pi_up = _polyline[i] - diri * _upward_offsets[i];
//		Eigen::Vector3d pj_up = _polyline[j] - dirj * _upward_offsets[j];
//
//		double len_up = (pj_up - pi_up).norm();
//		if (len_up <= collapse_eps)
//		{
//			_is_upward_collapsed[i] = true;
//		}
//
//		// compute offset points for downward (along vertex direction)
//		Eigen::Vector3d pi_down = _polyline[i] + diri * _downward_offsets[i];
//		Eigen::Vector3d pj_down = _polyline[j] + dirj * _downward_offsets[j];
//
//		double len_down = (pj_down - pi_down).norm();
//		if (len_down <= collapse_eps)
//		{
//			_is_downward_collapsed[i] = true;
//		}
//	}
//
//	// Now check for self-intersection of the swept-surface mesh
//	bool is_construction_successful = true;
//
//	//if (0)
//	//{
//	//	std::vector<std::pair<boost::graph_traits<SurfaceMeshExact>::face_descriptor, boost::graph_traits<SurfaceMeshExact>::face_descriptor>> intersected_tris;
//	//	CGAL::Polygon_mesh_processing::self_intersections(swept_mesh, std::back_inserter(intersected_tris));
//	//	if (!intersected_tris.empty()) {
//	//
//	//		// visualize intersected triangles if needed
//	//		if (_render != nullptr) {
//	//			for (const auto& fit_pair : intersected_tris) {
//	//				boost::graph_traits<SurfaceMeshExact>::face_descriptor f1 = fit_pair.first;
//	//				boost::graph_traits<SurfaceMeshExact>::face_descriptor f2 = fit_pair.second;
//	//				// Render f1 in red
//	//				std::vector<Eigen::Vector3d> f1_pts;
//	//				for (auto vhi : CGAL::vertices_around_face(swept_mesh.halfedge(f1), swept_mesh)) {
//	//					auto p = swept_mesh.point(vhi);
//	//					f1_pts.push_back(Eigen::Vector3d(CGAL::to_double(p.x()), CGAL::to_double(p.y()), CGAL::to_double(p.z())));
//	//					_render->AddPoint(Eigen::Vector3d(CGAL::to_double(p.x()), CGAL::to_double(p.y()), CGAL::to_double(p.z())), Eigen::Vector3d(1, 0, 0));
//	//				}
//	//				// add edges
//	//				for (size_t i = 0; i < f1_pts.size(); ++i) {
//	//					_render->AddEdge(f1_pts[i], f1_pts[(i + 1) % f1_pts.size()], Eigen::Vector3d(1, 0, 0));
//	//				}
//	//
//	//				// Render f2 in blue
//	//				std::vector<Eigen::Vector3d> f2_pts;
//	//				for (auto vhi : CGAL::vertices_around_face(swept_mesh.halfedge(f2), swept_mesh)) {
//	//					auto p = swept_mesh.point(vhi);
//	//					f2_pts.push_back(Eigen::Vector3d(CGAL::to_double(p.x()), CGAL::to_double(p.y()), CGAL::to_double(p.z())));
//	//					_render->AddPoint(Eigen::Vector3d(CGAL::to_double(p.x()), CGAL::to_double(p.y()), CGAL::to_double(p.z())), Eigen::Vector3d(0, 0, 1));
//	//				}
//	//				// add edges
//	//				for (size_t i = 0; i < f2_pts.size(); ++i) {
//	//					_render->AddEdge(f2_pts[i], f2_pts[(i + 1) % f2_pts.size()], Eigen::Vector3d(0, 0, 1));
//	//				}
//	//			}
//	//		}
//	//
//	//		is_construction_successful = false;
//	//	}
//	//}
//	if (_test_intersection)
//	{
//		// Build one combined swept mesh (triangulated quads) for both upward and downward swept surfaces
//		SurfaceMeshExact swept_mesh;
//		// We'll store vertex indices per original vertex and per direction to avoid duplications
//		//vector<SurfaceMeshExact::Vertex_index> orig_vid(N);
//		vector<SurfaceMeshExact::Vertex_index> up_vid(N);
//		vector<SurfaceMeshExact::Vertex_index> down_vid(N);
//		for (int i = 0; i < (int)N; ++i) {
//			//orig_vid[i] = swept_mesh.add_vertex(SurfaceMeshExact::Point(_polyline[i][0], _polyline[i][1], _polyline[i][2]));
//
//			Eigen::Vector3d dir = _vertex_offset_direction[i];
//			double dn = dir.norm();
//			Eigen::Vector3d dirn = (dn < EPS) ? Eigen::Vector3d::Zero() : dir.normalized();
//
//			Eigen::Vector3d p_up = _polyline[i] - dirn * _upward_offsets[i];
//			Eigen::Vector3d p_down = _polyline[i] + dirn * _downward_offsets[i];
//
//			if (!_is_upward_collapsed[i])
//			{
//				up_vid[i] = swept_mesh.add_vertex(SurfaceMeshExact::Point(p_up[0], p_up[1], p_up[2]));
//			}
//
//			if (!_is_downward_collapsed[i])
//			{
//				down_vid[i] = swept_mesh.add_vertex(SurfaceMeshExact::Point(p_down[0], p_down[1], p_down[2]));
//			}
//		}
//		// set the collapsed up_vid,down_vid to the next valid vertex to avoid invalid indices
//		for (int i = 0; i < (int)N; ++i) {
//			if (_is_upward_collapsed[i]) {
//				// find next valid up_vid
//				int j = idx_next(i);
//				while (j != -1 && _is_upward_collapsed[j]) {
//					j = idx_next(j);
//				}
//				if (j != -1) {
//					up_vid[i] = up_vid[j];
//				}
//			}
//			if (_is_downward_collapsed[i]) {
//				// find next valid down_vid
//				int j = idx_next(i);
//				while (j != -1 && _is_downward_collapsed[j]) {
//					j = idx_next(j);
//				}
//				if (j != -1) {
//					down_vid[i] = down_vid[j];
//				}
//			}
//		}
//
//		// Create triangles for each edge, both directions
//		for (int i = 0; i < (int)N; ++i) {
//			int j = idx_next(i);
//			if (j == -1) continue;
//
//			//// Original edge vertices: oi, oj
//			//auto oi = orig_vid[i];
//			//auto oj = orig_vid[j];
//
//			// Upward quad: (oi, oj, up_j, up_i) -> two triangles (oi, oj, up_j) and (oi, up_j, up_i)
//			auto ui = up_vid[i];
//			auto uj = up_vid[j];
//			// Downward quad: (oi, oj, down_j, down_i)
//			auto di = down_vid[i];
//			auto dj = down_vid[j];
//			if (di != dj)
//			{
//				swept_mesh.add_face(di, dj, uj);
//			}
//			if (ui != uj)
//			{
//				swept_mesh.add_face(di, uj, ui);
//			}
//
//
//			//swept_mesh.add_face(oi, dj, oj); // flip orientation to keep consistent normal if required
//			//if (di != dj)
//			//{
//			//	swept_mesh.add_face(oi, di, dj);
//			//}
//		}
//
//		//cout<< "OffsetPolylines: swept mesh has " << swept_mesh.number_of_vertices() << " vertices and "
//		//	<< swept_mesh.number_of_faces() << " faces." << endl;
//		bool render_contacts = false;
//
//		vector<SurfaceMeshExact> offset_meshes; // individual offset meshes, testing intersections pairwise
//		for (int iPoint = 0; iPoint < (int)N; ++iPoint) {
//			int next = idx_next(iPoint);
//			if (next == -1) continue;
//
//			SurfaceMeshExact single_mesh;
//			//// Original edge vertices: oi, oj
//			//auto oi = single_mesh.add_vertex(SurfaceMeshExact::Point(_polyline[iPoint][0], _polyline[iPoint][1], _polyline[iPoint][2]));
//			//auto oj = single_mesh.add_vertex(SurfaceMeshExact::Point(_polyline[next][0], _polyline[next][1], _polyline[next][2]));
//			Eigen::Vector3d dir_current = _vertex_offset_direction[iPoint];
//			double dir_currentn = dir_current.norm();
//			Eigen::Vector3d dir_current_normalized = (dir_currentn < EPS) ? Eigen::Vector3d::Zero() : dir_current.normalized();
//			Eigen::Vector3d dir = _vertex_offset_direction[next];
//			double dirn_norm = dir.norm();
//			Eigen::Vector3d dirn = (dirn_norm < EPS) ? Eigen::Vector3d::Zero() : dir.normalized();
//
//			// Upward quad: (oi, oj, up_j, up_i) -> two triangles (oi, oj, up_j) and (oi, up_j, up_i)
//			Eigen::Vector3d p_up_i = _polyline[iPoint] - dir_current_normalized * _upward_offsets[iPoint];
//			Eigen::Vector3d p_up_j = _polyline[next] - dirn * _upward_offsets[next];
//			auto ui = single_mesh.add_vertex(SurfaceMeshExact::Point(p_up_i[0], p_up_i[1], p_up_i[2]));
//			auto uj = single_mesh.add_vertex(SurfaceMeshExact::Point(p_up_j[0], p_up_j[1], p_up_j[2]));
//			// Downward quad: (oi, oj, down_j, down_i)
//			Eigen::Vector3d p_down_i = _polyline[iPoint] + dir_current_normalized * _downward_offsets[iPoint];
//			Eigen::Vector3d p_down_j = _polyline[next] + dirn * _downward_offsets[next];
//			auto di = single_mesh.add_vertex(SurfaceMeshExact::Point(p_down_i[0], p_down_i[1], p_down_i[2]));
//			auto dj = single_mesh.add_vertex(SurfaceMeshExact::Point(p_down_j[0], p_down_j[1], p_down_j[2]));
//			single_mesh.add_face(di, dj, uj);
//			single_mesh.add_face(di, uj, ui);
//
//			offset_meshes.push_back(single_mesh);
//
//			if (render_contacts && _render != nullptr) {
//				// render the oi, oj, up_i, up_j, down_i, down_j points and edges for the squares
//				_render->AddPoint(Eigen::Vector3d(p_up_i[0], p_up_i[1], p_up_i[2]), Eigen::Vector3d(0, 1, 0));
//				_render->AddPoint(Eigen::Vector3d(p_up_j[0], p_up_j[1], p_up_j[2]), Eigen::Vector3d(0, 1, 0));
//				_render->AddPoint(Eigen::Vector3d(p_down_i[0], p_down_i[1], p_down_i[2]), Eigen::Vector3d(0, 0, 1));
//				_render->AddPoint(Eigen::Vector3d(p_down_j[0], p_down_j[1], p_down_j[2]), Eigen::Vector3d(0, 0, 1));
//				_render->AddPoint(Eigen::Vector3d(_polyline[iPoint][0], _polyline[iPoint][1], _polyline[iPoint][2]), Eigen::Vector3d(1, 0, 0));
//				_render->AddPoint(Eigen::Vector3d(_polyline[next][0], _polyline[next][1], _polyline[next][2]), Eigen::Vector3d(1, 0, 0));
//				// lines connecting oi to up_i and down_i
//				_render->AddEdge(Eigen::Vector3d(_polyline[iPoint][0], _polyline[iPoint][1], _polyline[iPoint][2]),
//					Eigen::Vector3d(p_up_i[0], p_up_i[1], p_up_i[2]), Eigen::Vector3d(0, 1, 0));
//				_render->AddEdge(Eigen::Vector3d(_polyline[iPoint][0], _polyline[iPoint][1], _polyline[iPoint][2]),
//					Eigen::Vector3d(p_down_i[0], p_down_i[1], p_down_i[2]), Eigen::Vector3d(0, 0, 1));
//				// lines connecting oj to up_j and down_j
//				_render->AddEdge(Eigen::Vector3d(_polyline[next][0], _polyline[next][1], _polyline[next][2]),
//					Eigen::Vector3d(p_up_j[0], p_up_j[1], p_up_j[2]), Eigen::Vector3d(0, 1, 0));
//				_render->AddEdge(Eigen::Vector3d(_polyline[next][0], _polyline[next][1], _polyline[next][2]),
//					Eigen::Vector3d(p_down_j[0], p_down_j[1], p_down_j[2]), Eigen::Vector3d(0, 0, 1));
//				//lines connecting oi to oj
//				_render->AddEdge(Eigen::Vector3d(_polyline[iPoint][0], _polyline[iPoint][1], _polyline[iPoint][2]),
//					Eigen::Vector3d(_polyline[next][0], _polyline[next][1], _polyline[next][2]), Eigen::Vector3d(1, 0, 0));
//
//			}
//		}
//
//		// test intersections pairwise among offset_meshes
//		// avoid testing neighboring meshes sharing an edge
//		for (size_t i = 0; i < offset_meshes.size(); ++i) {
//			for (size_t j = i + 2; j < offset_meshes.size(); ++j) {
//				// skip neighboring meshes
//				if ((i == 0 && j == offset_meshes.size() - 1 && _is_closed)) {
//					continue;
//				}
//				bool is_intersect;
//				if ((!CGAL::is_triangle_mesh(offset_meshes[i])) || (!CGAL::is_triangle_mesh(offset_meshes[j]))) {
//					std::cerr << "WARNING ContactModel::OffsetPolylines Mesh is not triangle mesh.\n";
//					is_intersect = true;
//				}
//				else
//				{
//					is_intersect = CGAL::Polygon_mesh_processing::do_intersect(offset_meshes[i], offset_meshes[j]);
//
//					// visualize intersected meshes if needed
//					if (is_intersect && _render != nullptr && 0) {
//						// render mesh i in red
//						for (auto f : offset_meshes[i].faces()) {
//							std::vector<Eigen::Vector3d> f_pts;
//							for (auto vhi : CGAL::vertices_around_face(offset_meshes[i].halfedge(f), offset_meshes[i])) {
//								auto p = offset_meshes[i].point(vhi);
//								f_pts.push_back(Eigen::Vector3d(CGAL::to_double(p.x()), CGAL::to_double(p.y()), CGAL::to_double(p.z())));
//								_render->AddPoint(Eigen::Vector3d(CGAL::to_double(p.x()), CGAL::to_double(p.y()), CGAL::to_double(p.z())), Eigen::Vector3d(1, 0, 0));
//							}
//							// add edges
//							for (size_t k = 0; k < f_pts.size(); ++k) {
//								_render->AddEdge(f_pts[k], f_pts[(k + 1) % f_pts.size()], Eigen::Vector3d(1, 0, 0));
//							}
//						}
//						// render mesh j in blue
//						for (auto f : offset_meshes[j].faces()) {
//							std::vector<Eigen::Vector3d> f_pts;
//							for (auto vhi : CGAL::vertices_around_face(offset_meshes[j].halfedge(f), offset_meshes[j])) {
//								auto p = offset_meshes[j].point(vhi);
//								f_pts.push_back(Eigen::Vector3d(CGAL::to_double(p.x()), CGAL::to_double(p.y()), CGAL::to_double(p.z())));
//								_render->AddPoint(Eigen::Vector3d(CGAL::to_double(p.x()), CGAL::to_double(p.y()), CGAL::to_double(p.z())), Eigen::Vector3d(0, 0, 1));
//							}
//							// add edges
//							for (size_t k = 0; k < f_pts.size(); ++k) {
//								_render->AddEdge(f_pts[k], f_pts[(k + 1) % f_pts.size()], Eigen::Vector3d(0, 0, 1));
//							}
//						}
//					}
//				}
//
//				if (is_intersect) {
//					is_construction_successful = false;
//					break;
//				}
//			}
//			if (is_construction_successful == false) {
//				break;
//			}
//		}
//
//	}
//
//	// ========================================================================================
//	// Build final contact sequence mesh
//	// ========================================================================================
//
//	// We'll store vertex indices per original vertex and per direction to avoid duplications
//	vector<SurfaceMesh::Vertex_index> up_vid(N);
//	vector<SurfaceMesh::Vertex_index> down_vid(N);
//	for (int i = 0; i < (int)N; ++i) {
//
//		Eigen::Vector3d dir = _vertex_offset_direction[i];
//		double dn = dir.norm();
//		Eigen::Vector3d dirn = (dn < EPS) ? Eigen::Vector3d::Zero() : dir.normalized();
//
//		Eigen::Vector3d p_up = _polyline[i] - dirn * _upward_offsets[i];
//		Eigen::Vector3d p_down = _polyline[i] + dirn * _downward_offsets[i];
//
//		if (!_is_upward_collapsed[i])
//		{
//			up_vid[i] = _contact_sequence_mesh.add_vertex(SurfaceMesh::Point(p_up[0], p_up[1], p_up[2]));
//		}
//
//		if (!_is_downward_collapsed[i])
//		{
//			down_vid[i] = _contact_sequence_mesh.add_vertex(SurfaceMesh::Point(p_down[0], p_down[1], p_down[2]));
//		}
//	}
//	// set the collapsed up_vid,down_vid to the next valid vertex to avoid invalid indices
//	for (int i = 0; i < (int)N; ++i) {
//		if (_is_upward_collapsed[i]) {
//			// find next valid up_vid
//			int j = idx_next(i);
//			while (j != -1 && _is_upward_collapsed[j]) {
//				j = idx_next(j);
//			}
//			if (j != -1) {
//				up_vid[i] = up_vid[j];
//			}
//		}
//		if (_is_downward_collapsed[i]) {
//			// find next valid down_vid
//			int j = idx_next(i);
//			while (j != -1 && _is_downward_collapsed[j]) {
//				j = idx_next(j);
//			}
//			if (j != -1) {
//				down_vid[i] = down_vid[j];
//			}
//		}
//	}
//
//	// Create triangles for each edge, both directions
//	for (int i = 0; i < (int)N; ++i) {
//		int j = idx_next(i);
//		if (j == -1) continue;
//
//		//// Original edge vertices: oi, oj
//		//auto oi = orig_vid[i];
//		//auto oj = orig_vid[j];
//
//		// Upward quad: (oi, oj, up_j, up_i) -> two triangles (oi, oj, up_j) and (oi, up_j, up_i)
//		auto ui = up_vid[i];
//		auto uj = up_vid[j];
//		// Downward quad: (oi, oj, down_j, down_i)
//		auto di = down_vid[i];
//		auto dj = down_vid[j];
//		if (di != dj)
//		{
//			_contact_sequence_mesh.add_face(di, dj, uj);
//		}
//		if (ui != uj)
//		{
//			_contact_sequence_mesh.add_face(di, uj, ui);
//		}
//	}
//
//	////cout<< "OffsetPolylines: swept mesh has " << swept_mesh.number_of_vertices() << " vertices and "
//	////	<< swept_mesh.number_of_faces() << " faces." << endl;
//	//vector<SurfaceMesh::Vertex_index> vid_map(swept_mesh.number_of_vertices());
//	//for (auto v : swept_mesh.vertices()) {
//	//	auto p = swept_mesh.point(v);
//	//	vid_map[v] = _contact_sequence_mesh.add_vertex(SurfaceMesh::Point(p.x(), p.y(), p.z()));
//	//}
//	//for (auto f : swept_mesh.faces()) {
//	//	vector<SurfaceMesh::Vertex_index> face_vids;
//	//	for (auto v : CGAL::vertices_around_face(swept_mesh.halfedge(f), swept_mesh)) {
//	//		face_vids.push_back(vid_map[v]);
//	//	}
//	//	_contact_sequence_mesh.add_face(face_vids);
//	//}
//
//	return 	is_construction_successful;
//}

//bool ContactModel::OffsetPolylines(
//	const vector<Eigen::Vector3d>& _polyline,
//	bool _is_closed,
//	const vector<Eigen::Vector3d>& _vertex_offset_direction,
//	SurfaceMesh& _contact_sequence_mesh,
//	vector<double>& _upward_offsets,
//	vector<double>& _downward_offsets,
//	vector<bool>& _is_upward_collapsed,
//	vector<bool>& _is_downward_collapsed,
//	double _max_offset, RenderElements* _render) const
//{
//	const double THRESH = _max_offset;
//	const double EPS = 1e-12;
//
//	size_t N = _polyline.size();// number of vertices
//	if (N == 0) return false;
//	if (_vertex_offset_direction.size() != N) return false;
//
//
//	// helpers for index wrap
//	auto idx_prev = [&](int i)->int {
//		if (i == 0) return _is_closed ? (int)N - 1 : -1;
//		return i - 1;
//		};
//	auto idx_next = [&](int i)->int {
//		if (i == (int)N - 1) return _is_closed ? 0 : -1;
//		return i + 1;
//		};
//
//	// Build per-vertex lines (intersection of two planes)
//	vector<Kernel::Line_3> L(N);// L[i]: line at vertex i
//	for (int i = 0; i < (int)N; ++i) {
//		Eigen::Vector3d dir = _vertex_offset_direction[i];
//		Eigen::Vector3d dirn = dir.normalized();
//		Kernel::Point_3 cPi = to_cgal_pt(_polyline[i]);
//		Kernel::Point_3 cPiDir = to_cgal_pt(_polyline[i] + dirn);
//		L[i] = Kernel::Line_3(cPi, cPiDir);
//
//	}
//
//	//}
//	// For each vertex compute upward and downward offset candidates by intersecting L[i] with neighbors' lines
//	// i.e. fill _upward_offsets and _downward_offsets
//	_upward_offsets.assign(N, THRESH);
//	_downward_offsets.assign(N, THRESH);
//	for (int i = 0; i < (int)N; ++i) {
//		//if (!have_line[i]) { _upward_offsets[i] = THRESH; _downward_offsets[i] = THRESH; continue; }
//		int ip = idx_prev(i);
//		int in = idx_next(i);
//
//		vector<double> cands_up;// upward offset candidates; max size = 2
//		vector<double> cands_down;// downward offset candidates; max size = 2
//
//		// Evaluate intersection with line k and collect offset candidates
//		// k can be ip or in
//		// if intersection exists, compute t along vertex offset direction
//		// if t > 0, it's a downward offset candidate
//		// if t < 0, it's an upward offset candidate
//		{
//			//auto eval_with = [&](int k) {
//			//	if (k == -1 /*|| !have_line[k]*/) return;
//			//	auto inter = CGAL::intersection(L[i], L[k]);
//			//	if (!inter) return;
//			//	if (const Kernel::Point_3* pp = boost::get<Kernel::Point_3>(&*inter)) {
//			//		Eigen::Vector3d p = to_eigen(*pp);
//			//		Eigen::Vector3d Pi = _polyline[i];
//			//		Eigen::Vector3d dir = _vertex_offset_direction[i];
//			//		if (dir.squaredNorm() < EPS) return;
//			//		Eigen::Vector3d dirn = dir.normalized();
//			//		double t = (p - Pi).dot(dirn);
//			//		if (t > EPS) cands_down.push_back(std::abs(t));
//			//		else if (t < -EPS) cands_up.push_back(std::abs(t));
//			//	}
//			//	};
//		}
//		auto eval_with = [&](int k) {
//			if (k == -1) return;
//
//			// extract line i and line k as point + direction (Eigen)
//			Eigen::Vector3d p1 = to_eigen(L[i].point());
//			Eigen::Vector3d u = to_eigen_vector(L[i].to_vector());// direction vector
//			Eigen::Vector3d p2 = to_eigen(L[k].point());
//			Eigen::Vector3d v = to_eigen_vector(L[k].to_vector());// direction vector
//
//			// normalize directions if nonzero (keeps scale for t/s consistent)
//			double un = u.norm();
//			double vn = v.norm();
//			if (un < EPS || vn < EPS) return;
//			u /= un;
//			v /= vn;
//
//			// tolerance for the linear solve and distance test
//			double SOLVE_EPS = 1e-12;
//			double DIST_EPS = 1e-6; // adjust based on scene scale if needed
//
//			double t_param = 0.0, s_param = 0.0;
//			double dist = line_line_closest_points(p1, u, p2, v, SOLVE_EPS, t_param, s_param);
//
//			if (dist <= DIST_EPS) {
//				// compute midpoint of the closest pair as the intersection approximation
//				Eigen::Vector3d cp1 = p1 + u * t_param;
//				Eigen::Vector3d cp2 = p2 + v * s_param;
//				Eigen::Vector3d p = 0.5 * (cp1 + cp2);
//
//				Eigen::Vector3d Pi = _polyline[i];
//				Eigen::Vector3d dir = _vertex_offset_direction[i];
//				if (dir.squaredNorm() < EPS) return;
//				Eigen::Vector3d dirn = dir.normalized();
//				double t = (p - Pi).dot(dirn);
//				if (t > EPS) cands_down.push_back(std::abs(t));
//				else if (t < -EPS) cands_up.push_back(std::abs(t));
//			}
//			// otherwise treat as no intersection (too far / skew)
//			};
//
//		// this finds candidates from both neighbors; i.e. fill cands_up and cands_down
//		if (ip != -1) eval_with(ip);
//		if (in != -1) eval_with(in);
//
//		if (!cands_up.empty()) {
//			double mm = cands_up[0];
//			for (double v : cands_up) if (v < mm) mm = v;
//			_upward_offsets[i] = std::min(mm, THRESH);
//		}
//		else {
//			_upward_offsets[i] = THRESH;
//		}
//
//		if (!cands_down.empty()) {
//			double mm = cands_down[0];
//			for (double v : cands_down) if (v < mm) mm = v;
//			_downward_offsets[i] = std::min(mm, THRESH);
//		}
//		else {
//			_downward_offsets[i] = THRESH;
//		}
//	}
//
//	// Detect collapsed edges and record indices
//	// constants (tune to your scene scale)
//	const double ABS_COLLAPSE_EPS = 1e-12;
//	const double REL_COLLAPSE_EPS = 1e-9;
//	const double DIR_ZERO_EPS = 1e-12;
//	_is_upward_collapsed.resize(N, false);// edge starting at i is collapsed upward
//	_is_downward_collapsed.resize(N, false);// edge starting at i is collapsed downward
//	for (int i = 0; i < (int)N; ++i) {
//		int j = idx_next(i);
//		if (j == -1) continue;
//
//		// original edge length
//		double edge_len = (_polyline[j] - _polyline[i]).norm();
//		double collapse_eps = std::max(ABS_COLLAPSE_EPS, edge_len * REL_COLLAPSE_EPS);
//
//		// normalized directions (safe when direction is nearly zero)
//		Eigen::Vector3d di = _vertex_offset_direction[i];
//		Eigen::Vector3d dj = _vertex_offset_direction[j];
//
//		Eigen::Vector3d diri = (di.squaredNorm() <= DIR_ZERO_EPS) ? Eigen::Vector3d::Zero() : di.normalized();
//		Eigen::Vector3d dirj = (dj.squaredNorm() <= DIR_ZERO_EPS) ? Eigen::Vector3d::Zero() : dj.normalized();
//
//		// compute offset points for upward (opposite to vertex direction)
//		Eigen::Vector3d pi_up = _polyline[i] - diri * _upward_offsets[i];
//		Eigen::Vector3d pj_up = _polyline[j] - dirj * _upward_offsets[j];
//
//		double len_up = (pj_up - pi_up).norm();
//		if (len_up <= collapse_eps)
//		{
//			_is_upward_collapsed[i] = true;
//		}
//
//		// compute offset points for downward (along vertex direction)
//		Eigen::Vector3d pi_down = _polyline[i] + diri * _downward_offsets[i];
//		Eigen::Vector3d pj_down = _polyline[j] + dirj * _downward_offsets[j];
//
//		double len_down = (pj_down - pi_down).norm();
//		if (len_down <= collapse_eps)
//		{
//			_is_downward_collapsed[i] = true;
//		}
//	}
//	// Build one combined swept mesh (triangulated quads) for both upward and downward swept surfaces
//	SurfaceMeshExact swept_mesh;
//
//	// We'll store vertex indices per original vertex and per direction to avoid duplications
//	//vector<SurfaceMeshExact::Vertex_index> orig_vid(N);
//	vector<SurfaceMeshExact::Vertex_index> up_vid(N);
//	vector<SurfaceMeshExact::Vertex_index> down_vid(N);
//
//	for (int i = 0; i < (int)N; ++i) {
//		//orig_vid[i] = swept_mesh.add_vertex(SurfaceMeshExact::Point(_polyline[i][0], _polyline[i][1], _polyline[i][2]));
//
//		Eigen::Vector3d dir = _vertex_offset_direction[i];
//		double dn = dir.norm();
//		Eigen::Vector3d dirn = (dn < EPS) ? Eigen::Vector3d::Zero() : dir.normalized();
//
//		Eigen::Vector3d p_up = _polyline[i] - dirn * _upward_offsets[i];
//		Eigen::Vector3d p_down = _polyline[i] + dirn * _downward_offsets[i];
//
//		if (!_is_upward_collapsed[i])
//		{
//			up_vid[i] = swept_mesh.add_vertex(SurfaceMeshExact::Point(p_up[0], p_up[1], p_up[2]));
//		}
//
//		if (!_is_downward_collapsed[i])
//		{
//			down_vid[i] = swept_mesh.add_vertex(SurfaceMeshExact::Point(p_down[0], p_down[1], p_down[2]));
//		}
//	}
//	// set the collapsed up_vid,down_vid to the next valid vertex to avoid invalid indices
//	for (int i = 0; i < (int)N; ++i) {
//		if (_is_upward_collapsed[i]) {
//			// find next valid up_vid
//			int j = idx_next(i);
//			while (j != -1 && _is_upward_collapsed[j]) {
//				j = idx_next(j);
//			}
//			if (j != -1) {
//				up_vid[i] = up_vid[j];
//			}
//		}
//		if (_is_downward_collapsed[i]) {
//			// find next valid down_vid
//			int j = idx_next(i);
//			while (j != -1 && _is_downward_collapsed[j]) {
//				j = idx_next(j);
//			}
//			if (j != -1) {
//				down_vid[i] = down_vid[j];
//			}
//		}
//	}
//
//
//	// Create triangles for each edge, both directions
//	for (int i = 0; i < (int)N; ++i) {
//		int j = idx_next(i);
//		if (j == -1) continue;
//
//		//// Original edge vertices: oi, oj
//		//auto oi = orig_vid[i];
//		//auto oj = orig_vid[j];
//
//		// Upward quad: (oi, oj, up_j, up_i) -> two triangles (oi, oj, up_j) and (oi, up_j, up_i)
//		auto ui = up_vid[i];
//		auto uj = up_vid[j];
//		// Downward quad: (oi, oj, down_j, down_i)
//		auto di = down_vid[i];
//		auto dj = down_vid[j];
//		if (di != dj)
//		{
//			swept_mesh.add_face(di, dj, uj);
//		}
//		if (ui != uj)
//		{
//			swept_mesh.add_face(di, uj, ui);
//		}
//
//
//		//swept_mesh.add_face(oi, dj, oj); // flip orientation to keep consistent normal if required
//		//if (di != dj)
//		//{
//		//	swept_mesh.add_face(oi, di, dj);
//		//}
//	}
//
//	//cout<< "OffsetPolylines: swept mesh has " << swept_mesh.number_of_vertices() << " vertices and "
//	//	<< swept_mesh.number_of_faces() << " faces." << endl;
//
//	vector<SurfaceMeshExact> offset_meshes; // individual offset meshes, testing intersections pairwise
//	for (int iPoint = 0; iPoint < (int)N; ++iPoint) {
//		int next = idx_next(iPoint);
//		if (next == -1) continue;
//
//		SurfaceMeshExact single_mesh;
//		//// Original edge vertices: oi, oj
//		//auto oi = single_mesh.add_vertex(SurfaceMeshExact::Point(_polyline[iPoint][0], _polyline[iPoint][1], _polyline[iPoint][2]));
//		//auto oj = single_mesh.add_vertex(SurfaceMeshExact::Point(_polyline[next][0], _polyline[next][1], _polyline[next][2]));
//		Eigen::Vector3d dir_current = _vertex_offset_direction[iPoint];
//		double dir_currentn = dir_current.norm();
//		Eigen::Vector3d dir_current_normalized = (dir_currentn < EPS) ? Eigen::Vector3d::Zero() : dir_current.normalized();
//		Eigen::Vector3d dir = _vertex_offset_direction[next];
//		double dirn_norm = dir.norm();
//		Eigen::Vector3d dirn = (dirn_norm < EPS) ? Eigen::Vector3d::Zero() : dir.normalized();
//
//		// Upward quad: (oi, oj, up_j, up_i) -> two triangles (oi, oj, up_j) and (oi, up_j, up_i)
//		Eigen::Vector3d p_up_i = _polyline[iPoint] - dir_current_normalized * _upward_offsets[iPoint];
//		Eigen::Vector3d p_up_j = _polyline[next] - dirn * _upward_offsets[next];
//		auto ui = single_mesh.add_vertex(SurfaceMeshExact::Point(p_up_i[0], p_up_i[1], p_up_i[2]));
//		auto uj = single_mesh.add_vertex(SurfaceMeshExact::Point(p_up_j[0], p_up_j[1], p_up_j[2]));
//		// Downward quad: (oi, oj, down_j, down_i)
//		Eigen::Vector3d p_down_i = _polyline[iPoint] + dir_current_normalized * _downward_offsets[iPoint];
//		Eigen::Vector3d p_down_j = _polyline[next] + dirn * _downward_offsets[next];
//		auto di = single_mesh.add_vertex(SurfaceMeshExact::Point(p_down_i[0], p_down_i[1], p_down_i[2]));
//		auto dj = single_mesh.add_vertex(SurfaceMeshExact::Point(p_down_j[0], p_down_j[1], p_down_j[2]));
//		single_mesh.add_face(di, dj, uj);
//		single_mesh.add_face(di, uj, ui);
//
//		offset_meshes.push_back(single_mesh);
//	}
//
//	// Now check for self-intersection of the swept-surface mesh
//	bool is_construction_successful = true;
//
//	if (0)
//	{
//		std::vector<std::pair<boost::graph_traits<SurfaceMeshExact>::face_descriptor, boost::graph_traits<SurfaceMeshExact>::face_descriptor>> intersected_tris;
//		CGAL::Polygon_mesh_processing::self_intersections(swept_mesh, std::back_inserter(intersected_tris));
//		if (!intersected_tris.empty()) {
//
//			// visualize intersected triangles if needed
//			if (_render != nullptr) {
//				for (const auto& fit_pair : intersected_tris) {
//					boost::graph_traits<SurfaceMeshExact>::face_descriptor f1 = fit_pair.first;
//					boost::graph_traits<SurfaceMeshExact>::face_descriptor f2 = fit_pair.second;
//					// Render f1 in red
//					std::vector<Eigen::Vector3d> f1_pts;
//					for (auto vhi : CGAL::vertices_around_face(swept_mesh.halfedge(f1), swept_mesh)) {
//						auto p = swept_mesh.point(vhi);
//						f1_pts.push_back(Eigen::Vector3d(CGAL::to_double(p.x()), CGAL::to_double(p.y()), CGAL::to_double(p.z())));
//						_render->AddPoint(Eigen::Vector3d(CGAL::to_double(p.x()), CGAL::to_double(p.y()), CGAL::to_double(p.z())), Eigen::Vector3d(1, 0, 0));
//					}
//					// add edges
//					for (size_t i = 0; i < f1_pts.size(); ++i) {
//						_render->AddEdge(f1_pts[i], f1_pts[(i + 1) % f1_pts.size()], Eigen::Vector3d(1, 0, 0));
//					}
//
//					// Render f2 in blue
//					std::vector<Eigen::Vector3d> f2_pts;
//					for (auto vhi : CGAL::vertices_around_face(swept_mesh.halfedge(f2), swept_mesh)) {
//						auto p = swept_mesh.point(vhi);
//						f2_pts.push_back(Eigen::Vector3d(CGAL::to_double(p.x()), CGAL::to_double(p.y()), CGAL::to_double(p.z())));
//						_render->AddPoint(Eigen::Vector3d(CGAL::to_double(p.x()), CGAL::to_double(p.y()), CGAL::to_double(p.z())), Eigen::Vector3d(0, 0, 1));
//					}
//					// add edges
//					for (size_t i = 0; i < f2_pts.size(); ++i) {
//						_render->AddEdge(f2_pts[i], f2_pts[(i + 1) % f2_pts.size()], Eigen::Vector3d(0, 0, 1));
//					}
//				}
//			}
//
//			is_construction_successful = false;
//		}
//	}
//	else
//	{
//		// test intersections pairwise among offset_meshes
//		// avoid testing neighboring meshes sharing an edge
//		for (size_t i = 0; i < offset_meshes.size(); ++i) {
//			for (size_t j = i + 2; j < offset_meshes.size(); ++j) {
//				// skip neighboring meshes
//				if ((i == 0 && j == offset_meshes.size() - 1 && _is_closed)) {
//					continue;
//				}
//				bool is_intersect = CGAL::Polygon_mesh_processing::do_intersect(offset_meshes[i], offset_meshes[j]);
//
//				// visualize intersected meshes if needed
//				if (is_intersect && _render != nullptr) {
//					// render mesh i in red
//					for (auto f : offset_meshes[i].faces()) {
//						std::vector<Eigen::Vector3d> f_pts;
//						for (auto vhi : CGAL::vertices_around_face(offset_meshes[i].halfedge(f), offset_meshes[i])) {
//							auto p = offset_meshes[i].point(vhi);
//							f_pts.push_back(Eigen::Vector3d(CGAL::to_double(p.x()), CGAL::to_double(p.y()), CGAL::to_double(p.z())));
//							_render->AddPoint(Eigen::Vector3d(CGAL::to_double(p.x()), CGAL::to_double(p.y()), CGAL::to_double(p.z())), Eigen::Vector3d(1, 0, 0));
//						}
//						// add edges
//						for (size_t k = 0; k < f_pts.size(); ++k) {
//							_render->AddEdge(f_pts[k], f_pts[(k + 1) % f_pts.size()], Eigen::Vector3d(1, 0, 0));
//						}
//					}
//					// render mesh j in blue
//					for (auto f : offset_meshes[j].faces()) {
//						std::vector<Eigen::Vector3d> f_pts;
//						for (auto vhi : CGAL::vertices_around_face(offset_meshes[j].halfedge(f), offset_meshes[j])) {
//							auto p = offset_meshes[j].point(vhi);
//							f_pts.push_back(Eigen::Vector3d(CGAL::to_double(p.x()), CGAL::to_double(p.y()), CGAL::to_double(p.z())));
//							_render->AddPoint(Eigen::Vector3d(CGAL::to_double(p.x()), CGAL::to_double(p.y()), CGAL::to_double(p.z())), Eigen::Vector3d(0, 0, 1));
//						}
//						// add edges
//						for (size_t k = 0; k < f_pts.size(); ++k) {
//							_render->AddEdge(f_pts[k], f_pts[(k + 1) % f_pts.size()], Eigen::Vector3d(0, 0, 1));
//						}
//					}
//				}
//
//				if (is_intersect) {
//					is_construction_successful = false;
//					break;
//				}
//			}
//			if (is_construction_successful == false) {
//				break;
//			}
//		}
//
//	}
//	// Optionally build _contact_sequence_mesh from mesh; left to user
//	//CgalMesh2OpenMesh(swept_mesh, _contact_sequence_mesh);
//
//	// convert swept_mesh to SurfaceMesh
//	vector<SurfaceMesh::Vertex_index> vid_map(swept_mesh.number_of_vertices());
//	for (auto v : swept_mesh.vertices()) {
//		auto p = swept_mesh.point(v);
//		vid_map[v] = _contact_sequence_mesh.add_vertex(SurfaceMesh::Point(p.x(), p.y(), p.z()));
//	}
//	for (auto f : swept_mesh.faces()) {
//		vector<SurfaceMesh::Vertex_index> face_vids;
//		for (auto v : CGAL::vertices_around_face(swept_mesh.halfedge(f), swept_mesh)) {
//			face_vids.push_back(vid_map[v]);
//		}
//		_contact_sequence_mesh.add_face(face_vids);
//	}
//
//
//	return 	is_construction_successful;
//}


