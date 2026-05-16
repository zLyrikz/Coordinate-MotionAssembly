#include "MeshProcess.h"
#include <set>
#include <cmath>

MeshProcess::MeshProcess(Mesh& mesh) : mesh_(mesh) {}

float MeshProcess::signed_distance(const Point& p, const Plane& plane) const {
    return (p - plane.point).dot(plane.normal);
}

MeshProcess::Point MeshProcess::intersect_edge_with_plane(const Point& p1, const Point& p2, const Plane& plane) const {
    Point dir = p2 - p1;
    float denom = plane.normal.dot(dir);
    if (std::abs(denom) < 1e-6f) return p1; // Parallel
    float t = ((plane.point - p1).dot(plane.normal)) / denom;
    return p1 + dir * t;
}

void MeshProcess::compute_plane_intersections(VertexHandle vh, const Plane& plane,
    std::vector<EdgeHandle>& intersected_edges,
    std::vector<FaceHandle>& intersected_faces,
    std::vector<Point>& intersection_points) 
{
    std::set<EdgeHandle> seen_edges;

    for (auto vf_it = mesh_.vf_iter(vh); vf_it.is_valid(); ++vf_it) 
    {
        FaceHandle fh = *vf_it;
        bool face_intersects = false;

        for (auto fhe_it = mesh_.fh_iter(fh); fhe_it.is_valid(); ++fhe_it) {
            auto heh = *fhe_it;
            VertexHandle from_v = mesh_.from_vertex_handle(heh);
            VertexHandle to_v = mesh_.to_vertex_handle(heh);

            if (from_v == vh || to_v == vh) continue;

            Point p0 = mesh_.point(from_v);
            Point p1 = mesh_.point(to_v);

            float d0 = signed_distance(p0, plane);
            float d1 = signed_distance(p1, plane);

            if (d0 * d1 < 0) {
                EdgeHandle eh = mesh_.edge_handle(heh);

                if (seen_edges.insert(eh).second) {
                    Point ip = intersect_edge_with_plane(p0, p1, plane);
                    intersected_edges.push_back(eh);
                    intersection_points.push_back(ip);
                }

                face_intersects = true;
            }
        }

        if (face_intersects) {
            intersected_faces.push_back(fh);
        }
    }
}
