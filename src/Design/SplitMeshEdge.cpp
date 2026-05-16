#include "SplitMeshEdge.h"
#include "Design/SurfaceContactInfo.h"
#include <unordered_set>
#include <unordered_map>
#include <sstream>
#include <iomanip>
#include <algorithm>

SplitMeshEdge::SplitMeshEdge(const OpenPolyMesh& _original_mesh)
    : original_mesh_(_original_mesh) {
	remeshed_mesh_ = original_mesh_; // copy the original mesh
	remeshed_mesh_.request_face_status();// prepare for delete faces operation
}

void SplitMeshEdge::SplitMiddleEdge(const array<int, 2>& _one_key_contact_pair, const std::vector<FaceCluster::ClusterInfo>& orig_clusters,
    std::vector<FaceCluster::ClusterInfo>& _out, OpenPolyMesh& _remeshed)
{
    std::unordered_map<int, std::vector<OpenPolyMesh::HalfedgeHandle>> subdiv_map_handle;
    SurfaceContactInfo find_contact_edges(original_mesh_, orig_clusters);

    const array<int, 2>& contact_pair = _one_key_contact_pair;
    int part_id1 = contact_pair[0];
    int part_id2 = contact_pair[1];
    // find contact edges for this pair
    int smaller_part_id = std::min(part_id1, part_id2);
    int larger_part_id = std::max(part_id1, part_id2);
    SurfaceContactInfo::ContactInfo contact_edge;
    find_contact_edges.ComputeContactEdges(smaller_part_id, larger_part_id, contact_edge);

    //cout << "contact_edge.contact_edges.size() = " << contact_edge.contact_edges.size() << endl;
    // check split_edge and insert_edge doc here 
    //  I find that insert edge automatically creates the opposite halfedge,
    // (i.e. it split the face in half, the old face id is the other half, the new face is the new half)
    // if I insert the opposite halfedge, it will create a boundary seam at the split edge.
    // https://www.graphics.rwth-aachen.de/media/openmesh_static/Documentations/OpenMesh-9.0-Documentation/a02618.html#ab0b6766663c8bf454322d203fc8c6698


	const auto& middle_edge = contact_edge.contact_edges[contact_edge.contact_edges.size() / 2]; // take the middle edge to split
    // split the edge in the remeshed mesh
    OpenPolyMesh::EdgeHandle eh = remeshed_mesh_.edge_handle(middle_edge);

    // find the middle point of the edge
    OpenPolyMesh::HalfedgeHandle heh0 = remeshed_mesh_.halfedge_handle(eh, 0);
    OpenPolyMesh::VertexHandle v0 = remeshed_mesh_.from_vertex_handle(heh0);
    OpenPolyMesh::VertexHandle v1 = remeshed_mesh_.to_vertex_handle(heh0);
    OpenPolyMesh::Point p0 = remeshed_mesh_.point(v0);
    OpenPolyMesh::Point p1 = remeshed_mesh_.point(v1);
    OpenPolyMesh::Point mid_point = (p0 + p1) / 2.0;
    // add a new vertex at the middle point
    OpenPolyMesh::VertexHandle new_vh = remeshed_mesh_.add_vertex(mid_point);
    vector<OpenPolyMesh::HalfedgeHandle> two_heh = { remeshed_mesh_.halfedge_handle(eh, 0), remeshed_mesh_.halfedge_handle(eh, 1) };
    vector<OpenPolyMesh::FaceHandle> two_fh = { remeshed_mesh_.face_handle(two_heh[0]), remeshed_mesh_.face_handle(two_heh[1]) };

    // split the edge
    remeshed_mesh_.split_edge(eh, new_vh);
    //cout << "newly created vertex id: " << new_vh.idx() << endl;// id is n_vertices()


    // split the face to two that contains this edge, split at the new vertex
    for (int iHalf = 0; iHalf < two_fh.size(); ++iHalf)
    {
        // get the face handle of the halfedge
        int orig_face_id = two_fh[iHalf].idx();// remember the original face id

        // split the face to two by insert two halfedges
        // find the halfedge of this face that has the new vertex as from vertex
        OpenPolyMesh::HalfedgeHandle heh_to_new_vertex;// to vertex of the halfedge is the new vertex
        for (auto heh_iter = remeshed_mesh_.fh_begin(two_fh[iHalf]); heh_iter.is_valid(); ++heh_iter)
        {
            if (remeshed_mesh_.to_vertex_handle(*heh_iter) == new_vh)
            {
                heh_to_new_vertex = *heh_iter;
                break;
            }
        }
        OpenPolyMesh::HalfedgeHandle heh_from_new_vertex;// from vertex of the halfedge is the new vertex
        for (auto heh_iter = remeshed_mesh_.fh_begin(two_fh[iHalf]); heh_iter.is_valid(); ++heh_iter)
        {
            if (remeshed_mesh_.from_vertex_handle(*heh_iter) == new_vh)
            {
                heh_from_new_vertex = *heh_iter;
                break;
            }
        }

        // the halfedge that will be connected to split the face
        OpenPolyMesh::HalfedgeHandle connected_heh_prev = remeshed_mesh_.next_halfedge_handle(heh_from_new_vertex);
        OpenPolyMesh::VertexHandle connected_vh = remeshed_mesh_.to_vertex_handle(connected_heh_prev);
        OpenPolyMesh::HalfedgeHandle connected_heh_next = remeshed_mesh_.next_halfedge_handle(connected_heh_prev);

        // the new halfedges that will be inserted to split the face
        OpenPolyMesh::HalfedgeHandle new_halfedge1 = remeshed_mesh_.insert_edge(heh_to_new_vertex, connected_heh_next);

        //OpenPolyMesh::HalfedgeHandle new_halfedge2 = remeshed_mesh_.insert_edge(connected_heh_prev, heh_from_new_vertex);
        //cout << "nubmer of faces after insert: " << remeshed_mesh_.n_faces() << endl;

        // store the two new faces ids // new face id is n_faces()

        //vector<OpenMesh::FaceHandle> two_new_fh = { remeshed_mesh_.face_handle(new_halfedge1), remeshed_mesh_.face_handle(new_halfedge2) };
        subdiv_map_handle[orig_face_id].push_back(new_halfedge1);
        subdiv_map_handle[orig_face_id].push_back(remeshed_mesh_.opposite_halfedge_handle(new_halfedge1));
    }


    std::unordered_map<int, std::vector<int>> subdiv_map;
    for (const auto& pair : subdiv_map_handle) {
        subdiv_map[pair.first] = std::vector<int>(pair.second.size());
        for (size_t i = 0; i < pair.second.size(); ++i) {
            subdiv_map[pair.first][i] = remeshed_mesh_.face_handle(pair.second[i]).idx();
        }
    }

    _remeshed = remeshed_mesh_; // output the remeshed mesh
    if (_remeshed.has_face_normals())
    {
        _remeshed.update_face_normals();
    }
    if (_remeshed.has_vertex_normals())
    {
        _remeshed.update_vertex_normals();
    }

    // Map the clusters to the remeshed mesh
    _out = SplitMeshEdge::mapClusters(
        original_mesh_, // original mesh before remesh
        remeshed_mesh_, // mesh after remesh
        orig_clusters,
        subdiv_map
    );
}

void SplitMeshEdge::RedistributeRemesh(const vector<array<int, 2>>& _key_contact_pairs, const std::vector<FaceCluster::ClusterInfo>& orig_clusters,
    std::vector<FaceCluster::ClusterInfo>& _out, OpenPolyMesh& _remeshed)
{
    std::unordered_map<int, std::vector<OpenPolyMesh::HalfedgeHandle>> subdiv_map_handle;
    SurfaceContactInfo find_contact_edges(original_mesh_, orig_clusters);
    for (int iContact = 0; iContact < _key_contact_pairs.size(); ++iContact)
    {
        const array<int, 2>& contact_pair = _key_contact_pairs[iContact];
        int part_id1 = contact_pair[0];
        int part_id2 = contact_pair[1];
        // find contact edges for this pair
        int smaller_part_id = std::min(part_id1, part_id2);
        int larger_part_id = std::max(part_id1, part_id2);
        SurfaceContactInfo::ContactInfo contact_edge;
        find_contact_edges.ComputeContactEdges(smaller_part_id, larger_part_id, contact_edge);

        //cout << "contact_edge.contact_edges.size() = " << contact_edge.contact_edges.size() << endl;
        // check split_edge and insert_edge doc here 
        //  I find that insert edge automatically creates the opposite halfedge,
        // (i.e. it split the face in half, the old face id is the other half, the new face is the new half)
        // if I insert the opposite halfedge, it will create a boundary seam at the split edge.
        // https://www.graphics.rwth-aachen.de/media/openmesh_static/Documentations/OpenMesh-9.0-Documentation/a02618.html#ab0b6766663c8bf454322d203fc8c6698

        if (contact_edge.contact_edges.size() == 3)
        {
            const auto& middle_edge = contact_edge.contact_edges[1];
            // split the edge in the remeshed mesh
            OpenPolyMesh::EdgeHandle eh = remeshed_mesh_.edge_handle(middle_edge);
            if (!remeshed_mesh_.is_valid_handle(eh)) continue;

            // find the middle point of the edge
            OpenPolyMesh::HalfedgeHandle heh0 = remeshed_mesh_.halfedge_handle(eh, 0);
            OpenPolyMesh::VertexHandle v0 = remeshed_mesh_.from_vertex_handle(heh0);
            OpenPolyMesh::VertexHandle v1 = remeshed_mesh_.to_vertex_handle(heh0);
            OpenPolyMesh::Point p0 = remeshed_mesh_.point(v0);
            OpenPolyMesh::Point p1 = remeshed_mesh_.point(v1);
            OpenPolyMesh::Point mid_point = (p0 + p1) / 2.0;
            // add a new vertex at the middle point
            OpenPolyMesh::VertexHandle new_vh = remeshed_mesh_.add_vertex(mid_point);
            vector<OpenPolyMesh::HalfedgeHandle> two_heh = { remeshed_mesh_.halfedge_handle(eh, 0), remeshed_mesh_.halfedge_handle(eh, 1) };
            vector<OpenPolyMesh::FaceHandle> two_fh = { remeshed_mesh_.face_handle(two_heh[0]), remeshed_mesh_.face_handle(two_heh[1]) };

            // split the edge
            remeshed_mesh_.split_edge(eh, new_vh);
            //cout << "newly created vertex id: " << new_vh.idx() << endl;// id is n_vertices()


            // split the face to two that contains this edge, split at the new vertex
            for (int iHalf = 0; iHalf < two_fh.size(); ++iHalf)
            {
                // get the face handle of the halfedge
                int orig_face_id = two_fh[iHalf].idx();// remember the original face id

                // split the face to two by insert two halfedges
                // find the halfedge of this face that has the new vertex as from vertex
                OpenPolyMesh::HalfedgeHandle heh_to_new_vertex;// to vertex of the halfedge is the new vertex
                for (auto heh_iter = remeshed_mesh_.fh_begin(two_fh[iHalf]); heh_iter.is_valid(); ++heh_iter)
                {
                    if (remeshed_mesh_.to_vertex_handle(*heh_iter) == new_vh)
                    {
                        heh_to_new_vertex = *heh_iter;
                        break;
                    }
                }
                OpenPolyMesh::HalfedgeHandle heh_from_new_vertex;// from vertex of the halfedge is the new vertex
                for (auto heh_iter = remeshed_mesh_.fh_begin(two_fh[iHalf]); heh_iter.is_valid(); ++heh_iter)
                {
                    if (remeshed_mesh_.from_vertex_handle(*heh_iter) == new_vh)
                    {
                        heh_from_new_vertex = *heh_iter;
                        break;
                    }
                }

                // the halfedge that will be connected to split the face
                OpenPolyMesh::HalfedgeHandle connected_heh_prev = remeshed_mesh_.next_halfedge_handle(heh_from_new_vertex);
                OpenPolyMesh::VertexHandle connected_vh = remeshed_mesh_.to_vertex_handle(connected_heh_prev);
                OpenPolyMesh::HalfedgeHandle connected_heh_next = remeshed_mesh_.next_halfedge_handle(connected_heh_prev);

                // the new halfedges that will be inserted to split the face
                OpenPolyMesh::HalfedgeHandle new_halfedge1 = remeshed_mesh_.insert_edge(heh_to_new_vertex, connected_heh_next);

                //OpenPolyMesh::HalfedgeHandle new_halfedge2 = remeshed_mesh_.insert_edge(connected_heh_prev, heh_from_new_vertex);
                //cout << "nubmer of faces after insert: " << remeshed_mesh_.n_faces() << endl;

                // store the two new faces ids // new face id is n_faces()

                //vector<OpenMesh::FaceHandle> two_new_fh = { remeshed_mesh_.face_handle(new_halfedge1), remeshed_mesh_.face_handle(new_halfedge2) };
                subdiv_map_handle[orig_face_id].push_back(new_halfedge1);
                subdiv_map_handle[orig_face_id].push_back(remeshed_mesh_.opposite_halfedge_handle(new_halfedge1));
            }

        }
        else if (contact_edge.contact_edges.size() == 2)
        {
            for (const auto& edge : contact_edge.contact_edges)
            {
                // split the edge in the remeshed_mesh_ mesh
                OpenPolyMesh::EdgeHandle eh = remeshed_mesh_.edge_handle(edge);
                if (!remeshed_mesh_.is_valid_handle(eh)) continue;

                // find the middle point of the edge
                OpenPolyMesh::HalfedgeHandle heh0 = remeshed_mesh_.halfedge_handle(eh, 0);
                OpenPolyMesh::VertexHandle v0 = remeshed_mesh_.from_vertex_handle(heh0);
                OpenPolyMesh::VertexHandle v1 = remeshed_mesh_.to_vertex_handle(heh0);
                OpenPolyMesh::Point p0 = remeshed_mesh_.point(v0);
                OpenPolyMesh::Point p1 = remeshed_mesh_.point(v1);
                OpenPolyMesh::Point mid_point = (p0 + p1) / 2.0;
                // add a new vertex at the middle point
                OpenPolyMesh::VertexHandle new_vh = remeshed_mesh_.add_vertex(mid_point);
                vector<OpenPolyMesh::HalfedgeHandle> two_heh = { remeshed_mesh_.halfedge_handle(eh, 0), remeshed_mesh_.halfedge_handle(eh, 1) };
                vector<OpenPolyMesh::FaceHandle> two_fh = { remeshed_mesh_.face_handle(two_heh[0]), remeshed_mesh_.face_handle(two_heh[1]) };

                // split the edge
                remeshed_mesh_.split_edge(eh, new_vh);
                //cout << "newly created vertex id: " << new_vh.idx() << endl;// id is n_vertices()


                // split the face to two that contains this edge, split at the new vertex
                for (int iHalf = 0; iHalf < two_fh.size(); ++iHalf)
                {
                    // get the face handle of the halfedge
                    int orig_face_id = two_fh[iHalf].idx();// remember the original face id

                    // split the face to two by insert two halfedges
                    // find the halfedge of this face that has the new vertex as from vertex
                    OpenPolyMesh::HalfedgeHandle heh_to_new_vertex;// to vertex of the halfedge is the new vertex
                    for (auto heh_iter = remeshed_mesh_.fh_begin(two_fh[iHalf]); heh_iter.is_valid(); ++heh_iter)
                    {
                        if (remeshed_mesh_.to_vertex_handle(*heh_iter) == new_vh)
                        {
                            heh_to_new_vertex = *heh_iter;
                            break;
                        }
                    }
                    OpenPolyMesh::HalfedgeHandle heh_from_new_vertex;// from vertex of the halfedge is the new vertex
                    for (auto heh_iter = remeshed_mesh_.fh_begin(two_fh[iHalf]); heh_iter.is_valid(); ++heh_iter)
                    {
                        if (remeshed_mesh_.from_vertex_handle(*heh_iter) == new_vh)
                        {
                            heh_from_new_vertex = *heh_iter;
                            break;
                        }
                    }

                    // the halfedge that will be connected to split the face
                    OpenPolyMesh::HalfedgeHandle connected_heh_prev = remeshed_mesh_.next_halfedge_handle(heh_from_new_vertex);
                    OpenPolyMesh::VertexHandle connected_vh = remeshed_mesh_.to_vertex_handle(connected_heh_prev);
                    OpenPolyMesh::HalfedgeHandle connected_heh_next = remeshed_mesh_.next_halfedge_handle(connected_heh_prev);

                    // the new halfedges that will be inserted to split the face
                    OpenPolyMesh::HalfedgeHandle new_halfedge1 = remeshed_mesh_.insert_edge(heh_to_new_vertex, connected_heh_next);

                    //OpenPolyMesh::HalfedgeHandle new_halfedge2 = remeshed_mesh_.insert_edge(connected_heh_prev, heh_from_new_vertex);
                    //cout << "nubmer of faces after insert: " << remeshed_mesh_.n_faces() << endl;

                    // store the two new faces ids // new face id is n_faces()

                    //vector<OpenMesh::FaceHandle> two_new_fh = { remeshed_mesh_.face_handle(new_halfedge1), remeshed_mesh_.face_handle(new_halfedge2) };
                    subdiv_map_handle[orig_face_id].push_back(new_halfedge1);
                    subdiv_map_handle[orig_face_id].push_back(remeshed_mesh_.opposite_halfedge_handle(new_halfedge1));
                }
            }
        }
        else if (contact_edge.contact_edges.size() == 1) // TODO this case is not tested yet, may contain bug 
        {
            if (1)
            {
                // split the edge three times, at the 1/4, 2/4, 3/4 points of the edge
                const auto& edge = contact_edge.contact_edges[0];
                OpenPolyMesh::EdgeHandle eh = remeshed_mesh_.edge_handle(edge);
                if (!remeshed_mesh_.is_valid_handle(eh)) continue;
                // find the middle point of the edge
                OpenPolyMesh::HalfedgeHandle heh0 = remeshed_mesh_.halfedge_handle(eh, 0);
                OpenPolyMesh::VertexHandle v0 = remeshed_mesh_.from_vertex_handle(heh0);
                OpenPolyMesh::VertexHandle v1 = remeshed_mesh_.to_vertex_handle(heh0);
                OpenPolyMesh::Point p0 = remeshed_mesh_.point(v0);
                OpenPolyMesh::Point p1 = remeshed_mesh_.point(v1);
                OpenPolyMesh::Point mid_point2 = 0.5 * p0 + 0.5 * p1;
                OpenPolyMesh::Point mid_point1 = 0.5 * p0 + 0.5 * mid_point2;
                OpenPolyMesh::Point mid_point3 = 0.5 * mid_point2 + 0.5 * p1;
                // add three new vertices at the middle points
                OpenPolyMesh::VertexHandle new_vh1 = remeshed_mesh_.add_vertex(mid_point1);
                OpenPolyMesh::VertexHandle new_vh2 = remeshed_mesh_.add_vertex(mid_point2);
                OpenPolyMesh::VertexHandle new_vh3 = remeshed_mesh_.add_vertex(mid_point3);
                vector<OpenPolyMesh::HalfedgeHandle> two_heh = { remeshed_mesh_.halfedge_handle(eh, 0), remeshed_mesh_.halfedge_handle(eh, 1) };
                vector<OpenPolyMesh::FaceHandle> two_fh = { remeshed_mesh_.face_handle(two_heh[0]), remeshed_mesh_.face_handle(two_heh[1]) };
                // split the edge
                remeshed_mesh_.split_edge(eh, new_vh1);
                remeshed_mesh_.split_edge(eh, new_vh2);
                remeshed_mesh_.split_edge(eh, new_vh3);

                // the face of heh0                                                     
                int orig_face_id0 = two_fh[0].idx();// remember the original face id
                OpenPolyMesh::HalfedgeHandle heh_v2_to_v3 = remeshed_mesh_.find_halfedge(new_vh2, new_vh3);
                assert(remeshed_mesh_.face_handle(heh_v2_to_v3) == two_fh[0]);
                // the halfedge that will be connected to split the face
                OpenPolyMesh::HalfedgeHandle connected_heh_prev = remeshed_mesh_.next_halfedge_handle(remeshed_mesh_.next_halfedge_handle(heh_v2_to_v3));// next twice
                OpenPolyMesh::VertexHandle connected_vh = remeshed_mesh_.to_vertex_handle(connected_heh_prev);
                OpenPolyMesh::HalfedgeHandle connected_heh_next = remeshed_mesh_.next_halfedge_handle(connected_heh_prev);
                // the new halfedges that will be inserted to split the face
                OpenPolyMesh::HalfedgeHandle new_halfedge1 = remeshed_mesh_.insert_edge(heh_v2_to_v3, connected_heh_next);
                assert(remeshed_mesh_.prev_halfedge_handle(heh_v2_to_v3) == remeshed_mesh_.find_halfedge(new_vh1, new_vh2));
                OpenPolyMesh::HalfedgeHandle new_halfedge2 = remeshed_mesh_.insert_edge(remeshed_mesh_.find_halfedge(new_vh1, new_vh2)/*remeshed_mesh_.prev_halfedge_handle(heh_v2_to_v3)*/, connected_heh_next);
                OpenPolyMesh::HalfedgeHandle new_halfedge3 = remeshed_mesh_.insert_edge(remeshed_mesh_.find_halfedge(v0, new_vh1)/*remeshed_mesh_.prev_halfedge_handle(remeshed_mesh_.prev_halfedge_handle(heh_v2_to_v3))*/, connected_heh_next);
                subdiv_map_handle[orig_face_id0].push_back(new_halfedge1);
                subdiv_map_handle[orig_face_id0].push_back(new_halfedge2);
                subdiv_map_handle[orig_face_id0].push_back(new_halfedge3);
                subdiv_map_handle[orig_face_id0].push_back(remeshed_mesh_.opposite_halfedge_handle(new_halfedge1));

                // the face of heh1
                int orig_face_id1 = two_fh[1].idx();// remember the original face id
                OpenPolyMesh::HalfedgeHandle heh_v2_to_v1 = remeshed_mesh_.find_halfedge(new_vh2, new_vh1);
                assert(remeshed_mesh_.face_handle(heh_v2_to_v1) == two_fh[1]);
                // the halfedge that will be connected to split the face
                connected_heh_prev = remeshed_mesh_.next_halfedge_handle(remeshed_mesh_.next_halfedge_handle(heh_v2_to_v1));// next twice
                connected_vh = remeshed_mesh_.to_vertex_handle(connected_heh_prev);
                connected_heh_next = remeshed_mesh_.next_halfedge_handle(connected_heh_prev);
                // the new halfedges that will be inserted to split the face
                new_halfedge1 = remeshed_mesh_.insert_edge(heh_v2_to_v1, connected_heh_next);
                new_halfedge2 = remeshed_mesh_.insert_edge(remeshed_mesh_.find_halfedge(new_vh3, new_vh2)/*remeshed_mesh_.prev_halfedge_handle(heh_v2_to_v1)*/, connected_heh_next);
                new_halfedge3 = remeshed_mesh_.insert_edge(remeshed_mesh_.find_halfedge(v1, new_vh3)/*remeshed_mesh_.prev_halfedge_handle(remeshed_mesh_.prev_halfedge_handle(heh_v2_to_v1))*/, connected_heh_next);
                subdiv_map_handle[orig_face_id1].push_back(new_halfedge1);
                subdiv_map_handle[orig_face_id1].push_back(new_halfedge2);
                subdiv_map_handle[orig_face_id1].push_back(new_halfedge3);
                subdiv_map_handle[orig_face_id1].push_back(remeshed_mesh_.opposite_halfedge_handle(new_halfedge1));
            }
            //else
            //{
            //    // split the edge twice, at the one third and two thirds of the edge
            //    const auto& edge = contact_edge.contact_edges[0];
            //    OpenPolyMesh::EdgeHandle eh = remeshed.edge_handle(edge);
            //    if (!remeshed.is_valid_handle(eh)) continue;
            //    // find the middle point of the edge
            //    OpenPolyMesh::HalfedgeHandle heh0 = remeshed.halfedge_handle(eh, 0);
            //    OpenPolyMesh::VertexHandle v0 = remeshed.from_vertex_handle(heh0);
            //    OpenPolyMesh::VertexHandle v1 = remeshed.to_vertex_handle(heh0);
            //    OpenPolyMesh::Point p0 = remeshed.point(v0);
            //    OpenPolyMesh::Point p1 = remeshed.point(v1);
            //    OpenPolyMesh::Point mid_point1 = 2.0 / 3.0 * p0 + 1.0 / 3.0 * p1;
            //    OpenPolyMesh::Point mid_point2 = 1.0 / 3.0 * p0 + 2.0 / 3.0 * p1;
            //    // add two new vertices at the middle points
            //    OpenPolyMesh::VertexHandle new_vh1 = remeshed.add_vertex(mid_point1);
            //    OpenPolyMesh::VertexHandle new_vh2 = remeshed.add_vertex(mid_point2);
            //    vector<OpenPolyMesh::HalfedgeHandle> two_heh = { remeshed.halfedge_handle(eh, 0), remeshed.halfedge_handle(eh, 1) };
            //    vector<OpenPolyMesh::FaceHandle> two_fh = { remeshed.face_handle(two_heh[0]), remeshed.face_handle(two_heh[1]) };
            //    // split the edge
            //    remeshed.split_edge(eh, new_vh1);
            //    remeshed.split_edge(eh, new_vh2);
            //
            //    // the face of heh0                                                     
            //    int orig_face_id0 = two_fh[0].idx();// remember the original face id
            //    OpenPolyMesh::HalfedgeHandle heh_v1_to_v2 = remeshed.find_halfedge(new_vh1, new_vh2);
            //    assert(remeshed.face_handle(heh_v1_to_v2) == two_fh[0]);
            //    // the halfedge that will be connected to split the face
            //    OpenPolyMesh::HalfedgeHandle connected_heh_prev = remeshed.next_halfedge_handle(remeshed.next_halfedge_handle(heh_v1_to_v2));// next twice
            //    OpenPolyMesh::VertexHandle connected_vh = remeshed.to_vertex_handle(connected_heh_prev);
            //    OpenPolyMesh::HalfedgeHandle connected_heh_next = remeshed.next_halfedge_handle(connected_heh_prev);
            //    // the new halfedges that will be inserted to split the face
            //    OpenPolyMesh::HalfedgeHandle new_halfedge1 = remeshed.insert_edge(heh_v1_to_v2, connected_heh_next);
            //    OpenPolyMesh::HalfedgeHandle new_halfedge2 = remeshed.insert_edge(remeshed.prev_halfedge_handle(heh_v1_to_v2), connected_heh_next);
            //    subdiv_map_handle[orig_face_id0].push_back(new_halfedge1);
            //    subdiv_map_handle[orig_face_id0].push_back(new_halfedge2);
            //    subdiv_map_handle[orig_face_id0].push_back(remeshed.opposite_halfedge_handle(new_halfedge1));
            //
            //    // the face of heh1
            //    int orig_face_id1 = two_fh[0].idx();// remember the original face id
            //    OpenPolyMesh::HalfedgeHandle heh_v2_to_v1 = remeshed.find_halfedge(new_vh2, new_vh1);
            //    assert(remeshed.face_handle(heh_v2_to_v1) == two_fh[1]);
            //    // the halfedge that will be connected to split the face
            //    connected_heh_prev = remeshed.next_halfedge_handle(remeshed.next_halfedge_handle(heh_v2_to_v1));// next twice
            //    connected_vh = remeshed.to_vertex_handle(connected_heh_prev);
            //    connected_heh_next = remeshed.next_halfedge_handle(connected_heh_prev);
            //    // the new halfedges that will be inserted to split the face
            //    new_halfedge1 = remeshed.insert_edge(heh_v2_to_v1, connected_heh_next);
            //    new_halfedge2 = remeshed.insert_edge(remeshed.prev_halfedge_handle(heh_v2_to_v1), connected_heh_next);
            //    subdiv_map_handle[orig_face_id1].push_back(new_halfedge1);
            //    subdiv_map_handle[orig_face_id1].push_back(new_halfedge2);
            //    subdiv_map_handle[orig_face_id1].push_back(remeshed.opposite_halfedge_handle(new_halfedge1));
            //}
        }
    }

    std::unordered_map<int, std::vector<int>> subdiv_map;
    for (const auto& pair : subdiv_map_handle) {
        subdiv_map[pair.first] = std::vector<int>(pair.second.size());
        for (size_t i = 0; i < pair.second.size(); ++i) {
            subdiv_map[pair.first][i] = remeshed_mesh_.face_handle(pair.second[i]).idx();
        }
    }

	_remeshed = remeshed_mesh_; // output the remeshed mesh

    // Map the clusters to the remeshed mesh
    _out = SplitMeshEdge::mapClusters(
        original_mesh_, // original mesh before remesh
        remeshed_mesh_, // mesh after remesh
        orig_clusters,
        subdiv_map
    );
}

void SplitMeshEdge::RedistributeRemesh(const array<int, 2>& _one_key_contact_pair, const std::vector<FaceCluster::ClusterInfo>& orig_clusters, std::vector<FaceCluster::ClusterInfo>& _out, OpenPolyMesh& _remeshed)
{
    std::unordered_map<int, std::vector<OpenPolyMesh::HalfedgeHandle>> subdiv_map_handle;
    SurfaceContactInfo find_contact_edges(original_mesh_, orig_clusters);

    const array<int, 2>& contact_pair = _one_key_contact_pair;
    int part_id1 = contact_pair[0];
    int part_id2 = contact_pair[1];
    // find contact edges for this pair
    int smaller_part_id = std::min(part_id1, part_id2);
    int larger_part_id = std::max(part_id1, part_id2);
    SurfaceContactInfo::ContactInfo contact_edge;
    find_contact_edges.ComputeContactEdges(smaller_part_id, larger_part_id, contact_edge);

    //cout << "contact_edge.contact_edges.size() = " << contact_edge.contact_edges.size() << endl;
    // check split_edge and insert_edge doc here 
    //  I find that insert edge automatically creates the opposite halfedge,
    // (i.e. it split the face in half, the old face id is the other half, the new face is the new half)
    // if I insert the opposite halfedge, it will create a boundary seam at the split edge.
    // https://www.graphics.rwth-aachen.de/media/openmesh_static/Documentations/OpenMesh-9.0-Documentation/a02618.html#ab0b6766663c8bf454322d203fc8c6698

    if (contact_edge.contact_edges.size() == 3)
    {
        const auto& middle_edge = contact_edge.contact_edges[1];
        // split the edge in the remeshed mesh
        OpenPolyMesh::EdgeHandle eh = remeshed_mesh_.edge_handle(middle_edge);

        // find the middle point of the edge
        OpenPolyMesh::HalfedgeHandle heh0 = remeshed_mesh_.halfedge_handle(eh, 0);
        OpenPolyMesh::VertexHandle v0 = remeshed_mesh_.from_vertex_handle(heh0);
        OpenPolyMesh::VertexHandle v1 = remeshed_mesh_.to_vertex_handle(heh0);
        OpenPolyMesh::Point p0 = remeshed_mesh_.point(v0);
        OpenPolyMesh::Point p1 = remeshed_mesh_.point(v1);
        OpenPolyMesh::Point mid_point = (p0 + p1) / 2.0;
        // add a new vertex at the middle point
        OpenPolyMesh::VertexHandle new_vh = remeshed_mesh_.add_vertex(mid_point);
        vector<OpenPolyMesh::HalfedgeHandle> two_heh = { remeshed_mesh_.halfedge_handle(eh, 0), remeshed_mesh_.halfedge_handle(eh, 1) };
        vector<OpenPolyMesh::FaceHandle> two_fh = { remeshed_mesh_.face_handle(two_heh[0]), remeshed_mesh_.face_handle(two_heh[1]) };

        // split the edge
        remeshed_mesh_.split_edge(eh, new_vh);
        //cout << "newly created vertex id: " << new_vh.idx() << endl;// id is n_vertices()


        // split the face to two that contains this edge, split at the new vertex
        for (int iHalf = 0; iHalf < two_fh.size(); ++iHalf)
        {
            // get the face handle of the halfedge
            int orig_face_id = two_fh[iHalf].idx();// remember the original face id

            // split the face to two by insert two halfedges
            // find the halfedge of this face that has the new vertex as from vertex
            OpenPolyMesh::HalfedgeHandle heh_to_new_vertex;// to vertex of the halfedge is the new vertex
            for (auto heh_iter = remeshed_mesh_.fh_begin(two_fh[iHalf]); heh_iter.is_valid(); ++heh_iter)
            {
                if (remeshed_mesh_.to_vertex_handle(*heh_iter) == new_vh)
                {
                    heh_to_new_vertex = *heh_iter;
                    break;
                }
            }
            OpenPolyMesh::HalfedgeHandle heh_from_new_vertex;// from vertex of the halfedge is the new vertex
            for (auto heh_iter = remeshed_mesh_.fh_begin(two_fh[iHalf]); heh_iter.is_valid(); ++heh_iter)
            {
                if (remeshed_mesh_.from_vertex_handle(*heh_iter) == new_vh)
                {
                    heh_from_new_vertex = *heh_iter;
                    break;
                }
            }

            // the halfedge that will be connected to split the face
            OpenPolyMesh::HalfedgeHandle connected_heh_prev = remeshed_mesh_.next_halfedge_handle(heh_from_new_vertex);
            OpenPolyMesh::VertexHandle connected_vh = remeshed_mesh_.to_vertex_handle(connected_heh_prev);
            OpenPolyMesh::HalfedgeHandle connected_heh_next = remeshed_mesh_.next_halfedge_handle(connected_heh_prev);

            // the new halfedges that will be inserted to split the face
            OpenPolyMesh::HalfedgeHandle new_halfedge1 = remeshed_mesh_.insert_edge(heh_to_new_vertex, connected_heh_next);

            //OpenPolyMesh::HalfedgeHandle new_halfedge2 = remeshed_mesh_.insert_edge(connected_heh_prev, heh_from_new_vertex);
            //cout << "nubmer of faces after insert: " << remeshed_mesh_.n_faces() << endl;

            // store the two new faces ids // new face id is n_faces()

            //vector<OpenMesh::FaceHandle> two_new_fh = { remeshed_mesh_.face_handle(new_halfedge1), remeshed_mesh_.face_handle(new_halfedge2) };
            subdiv_map_handle[orig_face_id].push_back(new_halfedge1);
            subdiv_map_handle[orig_face_id].push_back(remeshed_mesh_.opposite_halfedge_handle(new_halfedge1));
        }

    }
    else if (contact_edge.contact_edges.size() == 2)
    {
        for (const auto& edge : contact_edge.contact_edges)
        {
            // split the edge in the remeshed_mesh_ mesh
            OpenPolyMesh::EdgeHandle eh = remeshed_mesh_.edge_handle(edge);
            if (!remeshed_mesh_.is_valid_handle(eh)) continue;

            // find the middle point of the edge
            OpenPolyMesh::HalfedgeHandle heh0 = remeshed_mesh_.halfedge_handle(eh, 0);
            OpenPolyMesh::VertexHandle v0 = remeshed_mesh_.from_vertex_handle(heh0);
            OpenPolyMesh::VertexHandle v1 = remeshed_mesh_.to_vertex_handle(heh0);
            OpenPolyMesh::Point p0 = remeshed_mesh_.point(v0);
            OpenPolyMesh::Point p1 = remeshed_mesh_.point(v1);
            OpenPolyMesh::Point mid_point = (p0 + p1) / 2.0;
            // add a new vertex at the middle point
            OpenPolyMesh::VertexHandle new_vh = remeshed_mesh_.add_vertex(mid_point);
            vector<OpenPolyMesh::HalfedgeHandle> two_heh = { remeshed_mesh_.halfedge_handle(eh, 0), remeshed_mesh_.halfedge_handle(eh, 1) };
            vector<OpenPolyMesh::FaceHandle> two_fh = { remeshed_mesh_.face_handle(two_heh[0]), remeshed_mesh_.face_handle(two_heh[1]) };

            // split the edge
            remeshed_mesh_.split_edge(eh, new_vh);
            //cout << "newly created vertex id: " << new_vh.idx() << endl;// id is n_vertices()


            // split the face to two that contains this edge, split at the new vertex
            for (int iHalf = 0; iHalf < two_fh.size(); ++iHalf)
            {
                // get the face handle of the halfedge
                int orig_face_id = two_fh[iHalf].idx();// remember the original face id

                // split the face to two by insert two halfedges
                // find the halfedge of this face that has the new vertex as from vertex
                OpenPolyMesh::HalfedgeHandle heh_to_new_vertex;// to vertex of the halfedge is the new vertex
                for (auto heh_iter = remeshed_mesh_.fh_begin(two_fh[iHalf]); heh_iter.is_valid(); ++heh_iter)
                {
                    if (remeshed_mesh_.to_vertex_handle(*heh_iter) == new_vh)
                    {
                        heh_to_new_vertex = *heh_iter;
                        break;
                    }
                }
                OpenPolyMesh::HalfedgeHandle heh_from_new_vertex;// from vertex of the halfedge is the new vertex
                for (auto heh_iter = remeshed_mesh_.fh_begin(two_fh[iHalf]); heh_iter.is_valid(); ++heh_iter)
                {
                    if (remeshed_mesh_.from_vertex_handle(*heh_iter) == new_vh)
                    {
                        heh_from_new_vertex = *heh_iter;
                        break;
                    }
                }

                // the halfedge that will be connected to split the face
                OpenPolyMesh::HalfedgeHandle connected_heh_prev = remeshed_mesh_.next_halfedge_handle(heh_from_new_vertex);
                OpenPolyMesh::VertexHandle connected_vh = remeshed_mesh_.to_vertex_handle(connected_heh_prev);
                OpenPolyMesh::HalfedgeHandle connected_heh_next = remeshed_mesh_.next_halfedge_handle(connected_heh_prev);

                // the new halfedges that will be inserted to split the face
                OpenPolyMesh::HalfedgeHandle new_halfedge1 = remeshed_mesh_.insert_edge(heh_to_new_vertex, connected_heh_next);

                //OpenPolyMesh::HalfedgeHandle new_halfedge2 = remeshed_mesh_.insert_edge(connected_heh_prev, heh_from_new_vertex);
                //cout << "nubmer of faces after insert: " << remeshed_mesh_.n_faces() << endl;

                // store the two new faces ids // new face id is n_faces()

                //vector<OpenMesh::FaceHandle> two_new_fh = { remeshed_mesh_.face_handle(new_halfedge1), remeshed_mesh_.face_handle(new_halfedge2) };
                subdiv_map_handle[orig_face_id].push_back(new_halfedge1);
                subdiv_map_handle[orig_face_id].push_back(remeshed_mesh_.opposite_halfedge_handle(new_halfedge1));
            }
        }
    }
    else if (contact_edge.contact_edges.size() == 1) // TODO this case is not tested yet, may contain bug 
    {
        if (1)
        {
            // split the edge three times, at the 1/4, 2/4, 3/4 points of the edge
            const auto& edge = contact_edge.contact_edges[0];
            OpenPolyMesh::EdgeHandle eh = remeshed_mesh_.edge_handle(edge);

            // find the middle point of the edge
            OpenPolyMesh::HalfedgeHandle heh0 = remeshed_mesh_.halfedge_handle(eh, 0);
            OpenPolyMesh::VertexHandle v0 = remeshed_mesh_.from_vertex_handle(heh0);
            OpenPolyMesh::VertexHandle v1 = remeshed_mesh_.to_vertex_handle(heh0);
            OpenPolyMesh::Point p0 = remeshed_mesh_.point(v0);
            OpenPolyMesh::Point p1 = remeshed_mesh_.point(v1);
            OpenPolyMesh::Point mid_point2 = 0.5 * p0 + 0.5 * p1;
            OpenPolyMesh::Point mid_point1 = 0.5 * p0 + 0.5 * mid_point2;
            OpenPolyMesh::Point mid_point3 = 0.5 * mid_point2 + 0.5 * p1;
            // add three new vertices at the middle points
            OpenPolyMesh::VertexHandle new_vh1 = remeshed_mesh_.add_vertex(mid_point1);
            OpenPolyMesh::VertexHandle new_vh2 = remeshed_mesh_.add_vertex(mid_point2);
            OpenPolyMesh::VertexHandle new_vh3 = remeshed_mesh_.add_vertex(mid_point3);
            vector<OpenPolyMesh::HalfedgeHandle> two_heh = { remeshed_mesh_.halfedge_handle(eh, 0), remeshed_mesh_.halfedge_handle(eh, 1) };
            vector<OpenPolyMesh::FaceHandle> two_fh = { remeshed_mesh_.face_handle(two_heh[0]), remeshed_mesh_.face_handle(two_heh[1]) };
            // split the edge
            remeshed_mesh_.split_edge(eh, new_vh1);
            remeshed_mesh_.split_edge(eh, new_vh2);
            remeshed_mesh_.split_edge(eh, new_vh3);

            // the face of heh0                                                     
            int orig_face_id0 = two_fh[0].idx();// remember the original face id
            OpenPolyMesh::HalfedgeHandle heh_v2_to_v3 = remeshed_mesh_.find_halfedge(new_vh2, new_vh3);
            assert(remeshed_mesh_.face_handle(heh_v2_to_v3) == two_fh[0]);
            // the halfedge that will be connected to split the face
            OpenPolyMesh::HalfedgeHandle connected_heh_prev = remeshed_mesh_.next_halfedge_handle(remeshed_mesh_.next_halfedge_handle(heh_v2_to_v3));// next twice
            OpenPolyMesh::VertexHandle connected_vh = remeshed_mesh_.to_vertex_handle(connected_heh_prev);
            OpenPolyMesh::HalfedgeHandle connected_heh_next = remeshed_mesh_.next_halfedge_handle(connected_heh_prev);
            // the new halfedges that will be inserted to split the face
            OpenPolyMesh::HalfedgeHandle new_halfedge1 = remeshed_mesh_.insert_edge(heh_v2_to_v3, connected_heh_next);
            assert(remeshed_mesh_.prev_halfedge_handle(heh_v2_to_v3) == remeshed_mesh_.find_halfedge(new_vh1, new_vh2));
            OpenPolyMesh::HalfedgeHandle new_halfedge2 = remeshed_mesh_.insert_edge(remeshed_mesh_.find_halfedge(new_vh1, new_vh2)/*remeshed_mesh_.prev_halfedge_handle(heh_v2_to_v3)*/, connected_heh_next);
            OpenPolyMesh::HalfedgeHandle new_halfedge3 = remeshed_mesh_.insert_edge(remeshed_mesh_.find_halfedge(v0, new_vh1)/*remeshed_mesh_.prev_halfedge_handle(remeshed_mesh_.prev_halfedge_handle(heh_v2_to_v3))*/, connected_heh_next);
            subdiv_map_handle[orig_face_id0].push_back(new_halfedge1);
            subdiv_map_handle[orig_face_id0].push_back(new_halfedge2);
            subdiv_map_handle[orig_face_id0].push_back(new_halfedge3);
            subdiv_map_handle[orig_face_id0].push_back(remeshed_mesh_.opposite_halfedge_handle(new_halfedge1));

            // the face of heh1
            int orig_face_id1 = two_fh[1].idx();// remember the original face id
            OpenPolyMesh::HalfedgeHandle heh_v2_to_v1 = remeshed_mesh_.find_halfedge(new_vh2, new_vh1);
            assert(remeshed_mesh_.face_handle(heh_v2_to_v1) == two_fh[1]);
            // the halfedge that will be connected to split the face
            connected_heh_prev = remeshed_mesh_.next_halfedge_handle(remeshed_mesh_.next_halfedge_handle(heh_v2_to_v1));// next twice
            connected_vh = remeshed_mesh_.to_vertex_handle(connected_heh_prev);
            connected_heh_next = remeshed_mesh_.next_halfedge_handle(connected_heh_prev);
            // the new halfedges that will be inserted to split the face
            new_halfedge1 = remeshed_mesh_.insert_edge(heh_v2_to_v1, connected_heh_next);
            new_halfedge2 = remeshed_mesh_.insert_edge(remeshed_mesh_.find_halfedge(new_vh3, new_vh2)/*remeshed_mesh_.prev_halfedge_handle(heh_v2_to_v1)*/, connected_heh_next);
            new_halfedge3 = remeshed_mesh_.insert_edge(remeshed_mesh_.find_halfedge(v1, new_vh3)/*remeshed_mesh_.prev_halfedge_handle(remeshed_mesh_.prev_halfedge_handle(heh_v2_to_v1))*/, connected_heh_next);
            subdiv_map_handle[orig_face_id1].push_back(new_halfedge1);
            subdiv_map_handle[orig_face_id1].push_back(new_halfedge2);
            subdiv_map_handle[orig_face_id1].push_back(new_halfedge3);
            subdiv_map_handle[orig_face_id1].push_back(remeshed_mesh_.opposite_halfedge_handle(new_halfedge1));

        }
        //else
        //{
        //    // split the edge twice, at the one third and two thirds of the edge
        //    const auto& edge = contact_edge.contact_edges[0];
        //    OpenPolyMesh::EdgeHandle eh = remeshed.edge_handle(edge);
        //    if (!remeshed.is_valid_handle(eh)) continue;
        //    // find the middle point of the edge
        //    OpenPolyMesh::HalfedgeHandle heh0 = remeshed.halfedge_handle(eh, 0);
        //    OpenPolyMesh::VertexHandle v0 = remeshed.from_vertex_handle(heh0);
        //    OpenPolyMesh::VertexHandle v1 = remeshed.to_vertex_handle(heh0);
        //    OpenPolyMesh::Point p0 = remeshed.point(v0);
        //    OpenPolyMesh::Point p1 = remeshed.point(v1);
        //    OpenPolyMesh::Point mid_point1 = 2.0 / 3.0 * p0 + 1.0 / 3.0 * p1;
        //    OpenPolyMesh::Point mid_point2 = 1.0 / 3.0 * p0 + 2.0 / 3.0 * p1;
        //    // add two new vertices at the middle points
        //    OpenPolyMesh::VertexHandle new_vh1 = remeshed.add_vertex(mid_point1);
        //    OpenPolyMesh::VertexHandle new_vh2 = remeshed.add_vertex(mid_point2);
        //    vector<OpenPolyMesh::HalfedgeHandle> two_heh = { remeshed.halfedge_handle(eh, 0), remeshed.halfedge_handle(eh, 1) };
        //    vector<OpenPolyMesh::FaceHandle> two_fh = { remeshed.face_handle(two_heh[0]), remeshed.face_handle(two_heh[1]) };
        //    // split the edge
        //    remeshed.split_edge(eh, new_vh1);
        //    remeshed.split_edge(eh, new_vh2);
        //
        //    // the face of heh0                                                     
        //    int orig_face_id0 = two_fh[0].idx();// remember the original face id
        //    OpenPolyMesh::HalfedgeHandle heh_v1_to_v2 = remeshed.find_halfedge(new_vh1, new_vh2);
        //    assert(remeshed.face_handle(heh_v1_to_v2) == two_fh[0]);
        //    // the halfedge that will be connected to split the face
        //    OpenPolyMesh::HalfedgeHandle connected_heh_prev = remeshed.next_halfedge_handle(remeshed.next_halfedge_handle(heh_v1_to_v2));// next twice
        //    OpenPolyMesh::VertexHandle connected_vh = remeshed.to_vertex_handle(connected_heh_prev);
        //    OpenPolyMesh::HalfedgeHandle connected_heh_next = remeshed.next_halfedge_handle(connected_heh_prev);
        //    // the new halfedges that will be inserted to split the face
        //    OpenPolyMesh::HalfedgeHandle new_halfedge1 = remeshed.insert_edge(heh_v1_to_v2, connected_heh_next);
        //    OpenPolyMesh::HalfedgeHandle new_halfedge2 = remeshed.insert_edge(remeshed.prev_halfedge_handle(heh_v1_to_v2), connected_heh_next);
        //    subdiv_map_handle[orig_face_id0].push_back(new_halfedge1);
        //    subdiv_map_handle[orig_face_id0].push_back(new_halfedge2);
        //    subdiv_map_handle[orig_face_id0].push_back(remeshed.opposite_halfedge_handle(new_halfedge1));
        //
        //    // the face of heh1
        //    int orig_face_id1 = two_fh[0].idx();// remember the original face id
        //    OpenPolyMesh::HalfedgeHandle heh_v2_to_v1 = remeshed.find_halfedge(new_vh2, new_vh1);
        //    assert(remeshed.face_handle(heh_v2_to_v1) == two_fh[1]);
        //    // the halfedge that will be connected to split the face
        //    connected_heh_prev = remeshed.next_halfedge_handle(remeshed.next_halfedge_handle(heh_v2_to_v1));// next twice
        //    connected_vh = remeshed.to_vertex_handle(connected_heh_prev);
        //    connected_heh_next = remeshed.next_halfedge_handle(connected_heh_prev);
        //    // the new halfedges that will be inserted to split the face
        //    new_halfedge1 = remeshed.insert_edge(heh_v2_to_v1, connected_heh_next);
        //    new_halfedge2 = remeshed.insert_edge(remeshed.prev_halfedge_handle(heh_v2_to_v1), connected_heh_next);
        //    subdiv_map_handle[orig_face_id1].push_back(new_halfedge1);
        //    subdiv_map_handle[orig_face_id1].push_back(new_halfedge2);
        //    subdiv_map_handle[orig_face_id1].push_back(remeshed.opposite_halfedge_handle(new_halfedge1));
        //}
    }
    

    std::unordered_map<int, std::vector<int>> subdiv_map;
    for (const auto& pair : subdiv_map_handle) {
        subdiv_map[pair.first] = std::vector<int>(pair.second.size());
        for (size_t i = 0; i < pair.second.size(); ++i) {
            subdiv_map[pair.first][i] = remeshed_mesh_.face_handle(pair.second[i]).idx();
        }
    }

    _remeshed = remeshed_mesh_; // output the remeshed mesh
    if (_remeshed.has_face_normals())
    {
        _remeshed.update_face_normals();
    }
    if (_remeshed.has_vertex_normals())
    {
        _remeshed.update_vertex_normals();
    }

    // Map the clusters to the remeshed mesh
    _out = SplitMeshEdge::mapClusters(
        original_mesh_, // original mesh before remesh
        remeshed_mesh_, // mesh after remesh
        orig_clusters,
        subdiv_map
    );


}

void SplitMeshEdge::SplitEveryEdgeInMiddle(const std::vector<EdgeHandle>& _edge_chain, const std::vector<FaceCluster::ClusterInfo>& orig_clusters, std::vector<FaceCluster::ClusterInfo>& _out, OpenPolyMesh& _remeshed)
{
    // Remesh and get the mapping from original faces to new faces
    auto subdiv_map = splitEdgesAndMapFaces(_edge_chain, remeshed_mesh_);
	_remeshed = remeshed_mesh_; // output the remeshed mesh

    // Map the clusters to the remeshed mesh
    _out = SplitMeshEdge::mapClusters(
        original_mesh_, // original mesh before remesh
        remeshed_mesh_, // mesh after remesh
        orig_clusters,
        subdiv_map
    );
}

std::unordered_map<int, std::vector<int>> SplitMeshEdge::splitEdgesAndMapFaces(const std::vector<EdgeHandle>& _edge_chain, OpenPolyMesh& _mesh) const {
    std::unordered_map<int, std::vector<HalfedgeHandle>> subdiv_map_handle;

    for (const auto& eh : _edge_chain) {
        if (!_mesh.is_valid_handle(eh)) continue;

        HalfedgeHandle heh0 = _mesh.halfedge_handle(eh, 0);
        VertexHandle v0 = _mesh.from_vertex_handle(heh0);
        VertexHandle v1 = _mesh.to_vertex_handle(heh0);
        Point p0 = _mesh.point(v0);
        Point p1 = _mesh.point(v1);
        Point mid_point = (p0 + p1) / 2.0;
        VertexHandle new_vh = _mesh.add_vertex(mid_point);

        std::vector<HalfedgeHandle> two_heh = { _mesh.halfedge_handle(eh, 0), _mesh.halfedge_handle(eh, 1) };
        std::vector<FaceHandle> two_fh = { _mesh.face_handle(two_heh[0]), _mesh.face_handle(two_heh[1]) };

        _mesh.split_edge(eh, new_vh);

        for (int iHalf = 0; iHalf < two_fh.size(); ++iHalf) {
            int orig_face_id = two_fh[iHalf].idx();

            HalfedgeHandle heh_to_new_vertex;
            for (auto heh_iter = _mesh.fh_begin(two_fh[iHalf]); heh_iter.is_valid(); ++heh_iter) {
                if (_mesh.to_vertex_handle(*heh_iter) == new_vh) {
                    heh_to_new_vertex = *heh_iter;
                    break;
                }
            }
            HalfedgeHandle heh_from_new_vertex;
            for (auto heh_iter = _mesh.fh_begin(two_fh[iHalf]); heh_iter.is_valid(); ++heh_iter) {
                if (_mesh.from_vertex_handle(*heh_iter) == new_vh) {
                    heh_from_new_vertex = *heh_iter;
                    break;
                }
            }
            HalfedgeHandle connected_heh_prev = _mesh.next_halfedge_handle(heh_from_new_vertex);
            HalfedgeHandle connected_heh_next = _mesh.next_halfedge_handle(connected_heh_prev);

            HalfedgeHandle new_halfedge1 = _mesh.insert_edge(heh_to_new_vertex, connected_heh_next);

            subdiv_map_handle[orig_face_id].push_back(new_halfedge1);
            subdiv_map_handle[orig_face_id].push_back(_mesh.opposite_halfedge_handle(new_halfedge1));
        }
    }

    std::unordered_map<int, std::vector<int>> subdiv_map;
    for (const auto& pair : subdiv_map_handle) {
        subdiv_map[pair.first] = std::vector<int>(pair.second.size());
        for (size_t i = 0; i < pair.second.size(); ++i) {
            subdiv_map[pair.first][i] = _mesh.face_handle(pair.second[i]).idx();
        }
    }
    return subdiv_map;
}

std::string SplitMeshEdge::makeFaceSignature(const OpenPolyMesh& mesh, FaceHandle fh) {
    std::vector<Point> P;
    for (auto fv = mesh.cfv_begin(fh); fv.is_valid(); ++fv)
        P.push_back(mesh.point(*fv));
    std::sort(P.begin(), P.end(), [](const Point& A, const Point& B) {
        if (A[0] != B[0]) return A[0] < B[0];
        if (A[1] != B[1]) return A[1] < B[1];
        return A[2] < B[2];
        });
    std::ostringstream oss;
    oss << std::fixed << std::setprecision(6);
    for (size_t i = 0; i < P.size(); ++i) {
        if (i) oss << '|';
        oss << P[i][0] << ',' << P[i][1] << ',' << P[i][2];
    }
    return oss.str();
}

std::vector<FaceCluster::ClusterInfo> SplitMeshEdge::mapClusters(
    const OpenPolyMesh& orig_mesh,
    const OpenPolyMesh& remeshed,
    const std::vector<FaceCluster::ClusterInfo>& orig_clusters,
    const std::unordered_map<int, std::vector<int>>& subdiv_map)
{
    std::unordered_multimap<std::string, int> sig2f;
    for (auto fh : remeshed.faces())
        sig2f.emplace(makeFaceSignature(remeshed, fh), fh.idx());

    std::vector<FaceCluster::ClusterInfo> out;
    out.reserve(orig_clusters.size());

    for (const auto& iCluster : orig_clusters) {
        FaceCluster::ClusterInfo cluster2;
        cluster2.label_ = iCluster.label_;
        cluster2.space_ids_ = iCluster.space_ids_;

        for (const auto& iRegion : iCluster.face_ids_) {
            std::vector<int> new_region;
            new_region.reserve(iRegion.size());

            for (int orig_f : iRegion) {
                auto sit = subdiv_map.find(orig_f);
                if (sit != subdiv_map.end()) {
                    new_region.insert(
                        new_region.end(),
                        sit->second.begin(),
                        sit->second.end()
                    );
                    continue;
                }

                auto fh0 = orig_mesh.face_handle(orig_f);
                auto sig = makeFaceSignature(orig_mesh, fh0);
                auto range = sig2f.equal_range(sig);
                if (range.first == range.second) {
                    throw std::runtime_error(
                        "remeshClusters: can't find face " +
                        std::to_string(orig_f)
                    );
                }
                new_region.push_back(range.first->second);
            }

            cluster2.face_ids_.push_back(std::move(new_region));
        }

        out.push_back(std::move(cluster2));
    }
    return out;
}