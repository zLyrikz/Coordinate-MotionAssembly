#include "PartBlocks.h"
using std::cout;
using std::endl;

PartBlocks::PartBlocks()
{
	part_id_ = -1;
}

PartBlocks::~PartBlocks()
{
}

void PartBlocks::ComputeBoundaryEdges(const OpenPolyMesh& _base_mesh) {
    boundary_edges_.clear();

    for (size_t i = 0; i < blocks_top_vertices_info_.size(); ++i) {
        const VertexInfo& vInfo = blocks_top_vertices_info_[i];
        if (!vInfo.is_boundary_)
            continue;

        // Process both edges stored at this boundary vertex
        for (auto edge : { vInfo.halfedge0_, vInfo.halfedge1_ }) {
            // Use OpenMesh API to get the two vertices of 'edge'
            // (Assume base_mesh is accessible and that get_endpoint returns a vertex handle)
            //auto heh = _base_mesh.halfedge_handle(edge, 0);  // get one halfedge of the edge
            const auto& heh = edge;  // get one halfedge of the edge
            int vertexA = _base_mesh.from_vertex_handle(heh).idx();
            int vertexB = _base_mesh.to_vertex_handle(heh).idx();
			int vertexA_local = global2local_vertex_id_[vertexA];
			int vertexB_local = global2local_vertex_id_[vertexB];

            // Determine which one is the current vertex and which is the neighbor.
            // Assume you have a mapping from base mesh vertex indices to your local indices.
            int currentLocal = i;  // current vertex Local index
            int neighborLocal = -1;
            if (vertexA_local == currentLocal)
                neighborLocal = vertexB_local;
            else if (vertexB_local == currentLocal)
                neighborLocal = vertexA_local;
            else
            {
				cout << "PartBlocks::ComputeBoundaryEdges Error: vertex not in the part!" << endl;
                continue;  // this edge does not correspond to the current vertex
            }

            // Avoid duplicates by ensuring we add the edge only once (e.g., when currentLocal < neighborLocal)
            if (currentLocal < neighborLocal) {
                BoundaryEdge bEdge;
                bEdge.vertex_local_from_ = vertexA_local;
                bEdge.vertex_local_to_ = vertexB_local;
                bEdge.halfedge_ = edge;
                boundary_edges_.push_back(bEdge);
            }
        }
    }
}

void PartBlocks::ComputeHalfedge2BoundaryMap()
{
	halfedge2boundary_map_.clear();
	halfedge2boundary_map_.reserve(boundary_edges_.size());
	for (size_t i = 0; i < boundary_edges_.size(); ++i) 
    {
		const BoundaryEdge& bEdge = boundary_edges_[i];
		halfedge2boundary_map_[bEdge.halfedge_.idx()] = i;
	}
}

int PartBlocks::GetGlobal2LocalVertexID(int _global_vertex_id) const
{
    auto it = global2local_vertex_id_.find(_global_vertex_id);
    if (it != global2local_vertex_id_.end())
    {
        return it->second;
    }
    return -1; // not found
};
