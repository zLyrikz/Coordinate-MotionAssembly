#include "Mesh/PolyMesh.h"
#include "Render/RenderElements.h"

#include <CGAL/Surface_mesh.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Polygon_mesh_processing/corefinement.h>
#include <CGAL/Polygon_mesh_processing/clip.h>
#include <CGAL/Polygon_mesh_processing/border.h>
#include <memory>


typedef CGAL::Exact_predicates_inexact_constructions_kernel K2;
typedef CGAL::Surface_mesh<K2::Point_3> SurfaceMeshExact;
typedef boost::graph_traits<SurfaceMeshExact>::vertex_descriptor vertex_descriptor_exact;
typedef boost::graph_traits<SurfaceMeshExact>::edge_descriptor edge_descriptor_exact;
typedef boost::graph_traits<SurfaceMeshExact>::halfedge_descriptor halfedge_descriptor_exact;
typedef boost::graph_traits<SurfaceMeshExact>::face_descriptor face_descriptor_exact;


using std::cout;
using std::endl;

// Extract ordered boundary cycles: each cycle is a vector of vertex_descriptor
void extract_ordered_boundary_cycles(const SurfaceMeshExact& mesh,
    std::vector<std::vector<vertex_descriptor_exact>>& cycles_out)
{
    cycles_out.clear();
    std::vector<halfedge_descriptor_exact> one_per_cycle;
    CGAL::Polygon_mesh_processing::border_halfedges(mesh, std::back_inserter(one_per_cycle)); // one halfedge per cycle

    for (halfedge_descriptor_exact h0 : one_per_cycle) {
        //detect if h0 is already in cycles_out
        bool already_processed = false;
        for (int i = 0; i < cycles_out.size(); ++i) {
            const auto& cycle = cycles_out[i];
            for (const auto& v : cycle) {
                if (v == mesh.target(h0)) {
                    already_processed = true;
                    break;
                }
            }
            if (already_processed) break;
        }
        if (already_processed) continue;

        std::vector<vertex_descriptor_exact> cycle;
        halfedge_descriptor_exact h = h0;
        do {
            cycle.push_back(mesh.target(h)); // target gives the vertex on the border
            h = mesh.next(h);                // walk along the border cycle
        } while (h != h0);
        cycles_out.push_back(std::move(cycle));
    }
}

// Build closed cone mesh by connecting each boundary loop to origin_point.
// Returns true if resulting cone has no border (closed).
bool build_cone_from_boundary(const SurfaceMeshExact& open_mesh,
    SurfaceMeshExact& cone_mesh,
    const K2::Point_3& origin_point, RenderElements* _render = nullptr)
{
    cone_mesh = open_mesh; // copy
    vertex_descriptor_exact origin_v = cone_mesh.add_vertex(origin_point);

    std::vector<std::vector<vertex_descriptor_exact>> cycles;
    extract_ordered_boundary_cycles(cone_mesh, cycles);

    cout << "Found " << cycles.size() << " boundary cycles.\n";
    cout << "each cycle has";
    for (const auto& verts : cycles) {
        cout << " " << verts.size();
    }
    cout << "\n";


    if (_render != nullptr)
    {
        // visualize the boundary cycles
        for (const auto& verts : cycles) {
            for (std::size_t i = 0; i < verts.size(); ++i) {
                vertex_descriptor_exact v0 = verts[i];
                vertex_descriptor_exact v1 = verts[(i + 1) % verts.size()];
                K2::Point_3 p0 = cone_mesh.point(v0);
                K2::Point_3 p1 = cone_mesh.point(v1);
                _render->AddEdge(Eigen::Vector3d(CGAL::to_double(p0.x()), CGAL::to_double(p0.y()), CGAL::to_double(p0.z())),
                    Eigen::Vector3d(CGAL::to_double(p1.x()), CGAL::to_double(p1.y()), CGAL::to_double(p1.z())),
                    Eigen::Vector3d(1.0, 0.0, 0.0));
            }
        }
    }

    if (cycles.empty()) {
        std::cerr << "No boundary cycles found\n";
        return false;
    }

    for (const auto& verts : cycles) {
        if (verts.size() < 3) continue;
        for (std::size_t i = 0; i < verts.size(); ++i) {
            vertex_descriptor_exact v0 = verts[i];
            vertex_descriptor_exact v1 = verts[(i + 1) % verts.size()];
            //K2::Point_3 p = cone_mesh.point(v0);
            //K2::Point_3 q = cone_mesh.point(v1);
            //K2::Point_3 r = cone_mesh.point(origin_v);

            //if (CGAL::collinear(p, q, r)) {
            //    std::cerr << "Skipping collinear triangle: "
            //        << p << " " << q << " " << r << "\n";
            //    continue;
            //}

            auto f = cone_mesh.add_face(v0, v1, origin_v);


            if (f == SurfaceMeshExact::null_face()) {
                // try reversed orientation
                f = cone_mesh.add_face(v1, v0, origin_v);
                if (f == SurfaceMeshExact::null_face()) {
                    std::cerr << "Failed to add face for edge; mesh may be non-manifold\n";

                    if (0) // debug
                    {
                        // convert cone_mesh back to PolyMesh for visualization
                        Eigen::MatrixXd v_tmp;
                        Eigen::MatrixXi f_tmp;
                        v_tmp.resize(cone_mesh.number_of_vertices(), 3);
                        int vidx = 0;
                        for (auto v_it = cone_mesh.vertices_begin(); v_it != cone_mesh.vertices_end(); ++v_it)
                        {
                            SurfaceMeshExact::Point p = cone_mesh.point(*v_it);
                            v_tmp.row(vidx) = Eigen::Vector3d(p[0], p[1], p[2]);
                            vidx++;
                        }
                        f_tmp.resize(cone_mesh.number_of_faces(), 3);
                        int fidx = 0;
                        for (auto f : cone_mesh.faces()) {
                            int vidx_in_face = 0;
                            for (auto vd : CGAL::vertices_around_face(cone_mesh.halfedge(f), cone_mesh)) {
                                // vd is a vertex_descriptor
                                f_tmp(fidx, vidx_in_face) = static_cast<std::size_t>(vd);
                                ++vidx_in_face;
                            }
                            ++fidx;
                        }
                        std::shared_ptr<PolyMesh<double>> no_touch_on_sphere_PolyMeshtype = make_shared<PolyMesh<double>>();
                        no_touch_on_sphere_PolyMeshtype->fromEigenMesh(v_tmp, v_tmp, f_tmp);

                        //addMesh(vector<shared_ptr<PolyMesh<double>>>{ no_touch_on_sphere_PolyMeshtype }, true, nullptr);
                    }

                    return false;
                }
            }
        }
    }

    // Check there are no border halfedges left
    return true;
}

SurfaceMeshExact cut_sphere_by_cone(
    const SurfaceMeshExact& sphere_mesh,
    const SurfaceMeshExact& cone_mesh)
{
    SurfaceMeshExact result;

    // Point-in-mesh tester
    CGAL::Side_of_triangle_mesh<SurfaceMeshExact, K2> inside(cone_mesh);

    // Map to avoid duplicating vertices
    std::unordered_map<K2::Point_3, SurfaceMeshExact::Vertex_index> vertex_map;

    for (auto f : sphere_mesh.faces())
    {
        auto h = sphere_mesh.halfedge(f);

        auto v0 = sphere_mesh.target(h);
        auto v1 = sphere_mesh.target(sphere_mesh.next(h));
        auto v2 = sphere_mesh.target(sphere_mesh.next(sphere_mesh.next(h)));

        K2::Point_3 p0 = sphere_mesh.point(v0);
        K2::Point_3 p1 = sphere_mesh.point(v1);
        K2::Point_3 p2 = sphere_mesh.point(v2);

        // Check if all vertices are inside the cone
        if (inside(p0) == CGAL::ON_BOUNDED_SIDE &&
            inside(p1) == CGAL::ON_BOUNDED_SIDE &&
            inside(p2) == CGAL::ON_BOUNDED_SIDE)
        {
            // Skip degenerate triangles
            if (CGAL::collinear(p0, p1, p2)) continue;

            // Add vertices (deduplicate)
            auto get_or_add = [&](const K2::Point_3& p) -> SurfaceMeshExact::Vertex_index {
                auto it = vertex_map.find(p);
                if (it != vertex_map.end()) return it->second;
                auto v = result.add_vertex(p);
                vertex_map[p] = v;
                return v;
                };

            SurfaceMeshExact::Vertex_index nv0 = get_or_add(p0);
            SurfaceMeshExact::Vertex_index nv1 = get_or_add(p1);
            SurfaceMeshExact::Vertex_index nv2 = get_or_add(p2);

            auto f_new = result.add_face(nv0, nv1, nv2);
            // optional: check if f_new == SurfaceMeshExact::null_face() to debug non-manifold issues
        }
    }

    // Remove isolated vertices
    CGAL::Polygon_mesh_processing::remove_isolated_vertices(result);

    return result;
}

//Compute no_touch_on_sphere = sphere_mesh clipped by cone built from noTouchMesh boundary
//Uses CGAL::Polygon_mesh_processing::clip (modifies a copy of the sphere)
bool compute_no_touch_on_sphere(const SurfaceMeshExact* noTouchMesh,
    const SurfaceMeshExact& sphere_mesh,
    SurfaceMeshExact& no_touch_on_sphere, RenderElements* _render = nullptr)
{
    if (!noTouchMesh) {
        std::cerr << "compute_no_touch_on_sphere: noTouchMesh is null\n";
        return false;
    }

    // The clipper (cone) must be closed
    K2::Point_3 origin(K2::FT(0), K2::FT(0), K2::FT(0));
    SurfaceMeshExact cone_mesh;
    if (!build_cone_from_boundary(*noTouchMesh, cone_mesh, origin, _render)) {
        std::cerr << "compute_no_touch_on_sphere: failed to build closed cone from boundary\n";
        return false;
    }


    // Make a working copy of the sphere (clip modifies the mesh in-place)
    SurfaceMeshExact sphere_copy = sphere_mesh;

    no_touch_on_sphere = cut_sphere_by_cone(sphere_copy, cone_mesh);

    //  // Perform clip: keep the part of sphere_copy that lies inside the cone_mesh.
    //  // The function returns true on success.
    //  bool ok = false;
    //  try {
          ////cout << "compute_no_touch_on_sphere: starting PMP::clip\n";
    //      ok = CGAL::Polygon_mesh_processing::clip(sphere_copy, cone_mesh);
          ////cout << "compute_no_touch_on_sphere: finished PMP::clip\n";
    //  }
    //  catch (const std::exception& e) {
    //      std::cerr << "compute_no_touch_on_sphere: exception during PMP::clip: " << e.what() << "\n";
    //      return false;
    //  }

    //  if (!ok) {
    //      std::cerr << "compute_no_touch_on_sphere: PMP::clip returned false\n";
    //      return false;
    //  }

    //  // Optionally clean up the result (remove isolated vertices)
    //  CGAL::Polygon_mesh_processing::remove_isolated_vertices(sphere_copy);

      // Return result
      //no_touch_on_sphere = std::move(sphere_copy);
    return true;
}