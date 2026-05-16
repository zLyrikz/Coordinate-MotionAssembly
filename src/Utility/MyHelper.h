#pragma once
#include "Render/RenderElements.h"
#include <CGAL/Surface_mesh.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>

typedef CGAL::Exact_predicates_inexact_constructions_kernel K2;
typedef CGAL::Surface_mesh<K2::Point_3> SurfaceMeshExact;
typedef boost::graph_traits<SurfaceMeshExact>::vertex_descriptor vertex_descriptor_exact;
typedef boost::graph_traits<SurfaceMeshExact>::edge_descriptor edge_descriptor_exact;
typedef boost::graph_traits<SurfaceMeshExact>::halfedge_descriptor halfedge_descriptor_exact;
typedef boost::graph_traits<SurfaceMeshExact>::face_descriptor face_descriptor_exact;

// Extract ordered boundary cycles: each cycle is a vector of vertex_descriptor
void extract_ordered_boundary_cycles(const SurfaceMeshExact& mesh,
    std::vector<std::vector<vertex_descriptor_exact>>& cycles_out);

// Build closed cone mesh by connecting each boundary loop to origin_point.
// Returns true if resulting cone has no border (closed).
bool build_cone_from_boundary(const SurfaceMeshExact& open_mesh,
    SurfaceMeshExact& cone_mesh,
    const K2::Point_3& origin_point, RenderElements* _render = nullptr);

SurfaceMeshExact cut_sphere_by_cone(
    const SurfaceMeshExact& sphere_mesh,
    const SurfaceMeshExact& cone_mesh);

//Compute no_touch_on_sphere = sphere_mesh clipped by cone built from noTouchMesh boundary
//Uses CGAL::Polygon_mesh_processing::clip (modifies a copy of the sphere)
bool compute_no_touch_on_sphere(const SurfaceMeshExact* noTouchMesh,
    const SurfaceMeshExact& sphere_mesh,
    SurfaceMeshExact& no_touch_on_sphere, RenderElements* _render = nullptr);