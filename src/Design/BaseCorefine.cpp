#include "BaseCorefine.h"
#include <Eigen/Geometry>
#include <CGAL/Polygon_mesh_processing/corefinement.h>
//#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>
namespace PMP = CGAL::Polygon_mesh_processing;
typedef CGAL::Exact_predicates_exact_constructions_kernel K;
typedef CGAL::Surface_mesh<K::Point_3> Surface_mesh;

void BaseCorefine::Corfine_DefaultNormal(const Eigen::Vector3d& _plane_center)
{
	const double plane_square_radius = 10.0;

	base_mesh_.triangulate();
	// convert OpenPolyMesh to Surface_mesh
	Surface_mesh base_mesh_cgal;
	// Map OpenMesh vertex handles to CGAL vertex indices
	std::unordered_map<OpenPolyMesh::VertexHandle, Surface_mesh::Vertex_index> vmap0;
	// Add vertices
	for (auto v : base_mesh_.vertices()) {
		auto p = base_mesh_.point(v);
		Surface_mesh::Vertex_index vi = base_mesh_cgal.add_vertex(K::Point_3(p[0], p[1], p[2]));
		vmap0[v] = vi;
	}
	// Add faces
	for (auto f : base_mesh_.faces()) {
		std::vector<Surface_mesh::Vertex_index> face_vertices;
		for (auto fv : base_mesh_.fv_range(f)) {
			face_vertices.push_back(vmap0[fv]);
		}
		if (face_vertices.size() >= 3) {
			base_mesh_cgal.add_face(face_vertices);
		}
	}

	// corefine the base mesh with cutting planes
	// the cutting planes are created at the contact part pair, with the normal being the relative velocity direction
	const vector<Eigen::Vector2i>& contact_pairs = *partGraph_->GetContactEdgesPointer();
	for (int iPair = 0; iPair < contact_pairs.size(); ++iPair)
	{
		const Eigen::Vector2i& pair = contact_pairs[iPair];

		Eigen::Vector3d normal;
		partGraph_->GetRelativeVelocity(pair[0], pair[1], normal);
		normal.normalize();

		// create the cutting plane, find two random tangent vectors on the plane
		Eigen::Vector3d tangent1, tangent2;
		if (std::abs(normal[0]) > 1e-4 || std::abs(normal[1]) > 1e-4)
		{
			tangent1 = Eigen::Vector3d(-normal[1], normal[0], 0).normalized();
		}
		else
		{
			tangent1 = Eigen::Vector3d(0, -normal[2], normal[1]).normalized();
		}
		tangent2 = normal.cross(tangent1).normalized();
		// create the cutting polygon
		Surface_mesh cutting_mesh;
		cutting_mesh.add_vertex(K::Point_3(_plane_center[0] + plane_square_radius * (tangent1[0] + tangent2[0]),
			_plane_center[1] + plane_square_radius * (tangent1[1] + tangent2[1]),
			_plane_center[2] + plane_square_radius * (tangent1[2] + tangent2[2])));
		cutting_mesh.add_vertex(K::Point_3(_plane_center[0] + plane_square_radius * (tangent1[0] - tangent2[0]),
			_plane_center[1] + plane_square_radius * (tangent1[1] - tangent2[1]),
			_plane_center[2] + plane_square_radius * (tangent1[2] - tangent2[2])));
		cutting_mesh.add_vertex(K::Point_3(_plane_center[0] + plane_square_radius * (-tangent1[0] - tangent2[0]),
			_plane_center[1] + plane_square_radius * (-tangent1[1] - tangent2[1]),
			_plane_center[2] + plane_square_radius * (-tangent1[2] - tangent2[2])));
		cutting_mesh.add_vertex(K::Point_3(_plane_center[0] + plane_square_radius * (-tangent1[0] + tangent2[0]),
			_plane_center[1] + plane_square_radius * (-tangent1[1] + tangent2[1]),
			_plane_center[2] + plane_square_radius * (-tangent1[2] + tangent2[2])));
		cutting_mesh.add_face(Surface_mesh::Vertex_index(0), Surface_mesh::Vertex_index(1), Surface_mesh::Vertex_index(2));
		cutting_mesh.add_face(Surface_mesh::Vertex_index(0), Surface_mesh::Vertex_index(2), Surface_mesh::Vertex_index(3));

		PMP::corefine(base_mesh_cgal, cutting_mesh);
	}

	// convert back to OpenPolyMesh
	base_mesh_.clear();
	// Map CGAL vertex indices to OpenMesh vertex handles
	std::unordered_map<Surface_mesh::Vertex_index, OpenPolyMesh::VertexHandle> vmap;
	// Add vertices
	for (auto v : base_mesh_cgal.vertices()) {
		const auto& point = base_mesh_cgal.point(v);
		OpenPolyMesh::VertexHandle vh = base_mesh_.add_vertex(OpenPolyMesh::Point(CGAL::to_double(point.x()), CGAL::to_double(point.y()), CGAL::to_double(point.z())));
		vmap[v] = vh;
	}
	// Add faces
	for (auto f : base_mesh_cgal.faces()) {
		std::vector<OpenPolyMesh::VertexHandle> face_vertices;
		for (auto v : base_mesh_cgal.vertices_around_face(base_mesh_cgal.halfedge(f))) {
			face_vertices.push_back(vmap[v]);
		}
		if (face_vertices.size() >= 3) {
			base_mesh_.add_face(face_vertices);
		}
	}
}
