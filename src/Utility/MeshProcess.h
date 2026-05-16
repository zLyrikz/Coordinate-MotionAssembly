#pragma once
#include <OpenMesh/Core/Mesh/PolyMesh_ArrayKernelT.hh>
#include <vector>

// never used!!!!
// was intended to use in TopologyDesign
class MeshProcess {
public:
    typedef OpenMesh::PolyMesh_ArrayKernelT<>  Mesh;
    typedef Mesh::Point                        Point;
    typedef Mesh::VertexHandle                 VertexHandle;
    typedef Mesh::EdgeHandle                   EdgeHandle;
    typedef Mesh::FaceHandle                   FaceHandle;

    struct Plane {
        Point point;
        Point normal;
    };

    MeshProcess(Mesh& mesh);

    // Computes intersection of the input plane with edges and faces in the 1-ring neighborhood of vertex vh,
    // excluding edges directly connected to vh
    void compute_plane_intersections(VertexHandle vh, const Plane& plane,
        std::vector<EdgeHandle>& intersected_edges,
        std::vector<FaceHandle>& intersected_faces,
        std::vector<Point>& intersection_points);

private:
    Mesh& mesh_;

    float signed_distance(const Point& p, const Plane& plane) const;
    Point intersect_edge_with_plane(const Point& p1, const Point& p2, const Plane& plane) const;
};

// example usage:
//#include "MeshProcess.hpp"
//#include <OpenMesh/Core/IO/MeshIO.hh>
//
//int main() {
//    MeshProcess::Mesh mesh;
//    OpenMesh::IO::read_mesh(mesh, "your_mesh.obj");
//
//    MeshProcess processor(mesh);
//
//    MeshProcess::VertexHandle selected_vh = MeshProcess::VertexHandle(42);
//    MeshProcess::Plane plane;
//    plane.point = mesh.point(selected_vh);
//    plane.normal = MeshProcess::Point(0.0f, 1.0f, 0.0f);
//
//    std::vector<MeshProcess::EdgeHandle> edges;
//    std::vector<MeshProcess::FaceHandle> faces;
//    std::vector<MeshProcess::Point> points;
//
//    processor.compute_plane_intersections(selected_vh, plane, edges, faces, points);
//
//    // Output or visualize results here
//}
