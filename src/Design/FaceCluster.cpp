#include "FaceCluster.h"

FaceCluster::FaceCluster(const vector<vector<int>>& _face_in_space_ids, const OpenPolyMesh& _base_mesh)
{
	base_mesh_ = &_base_mesh;

	// sort the inner vector<int> of face_in_space_ids_ to make sure the order is consistent
	sorted_face_in_space_ids_ = _face_in_space_ids;
	for (auto& space_ids : sorted_face_in_space_ids_)
	{
		std::sort(space_ids.begin(), space_ids.end());
	}
}

FaceCluster::~FaceCluster()
{
}

void FaceCluster::FindClusters()
{
    // start from a face, and find all edge connected faces with same space_ids_ using breadth-first search (BFS)  
    clusters_.clear();
    for (int i = 0; i < sorted_face_in_space_ids_.size(); ++i)
    {
        const auto& space_ids = sorted_face_in_space_ids_[i];
        if (space_ids.empty()) continue; // skip empty space ids  
        bool found = false;
        for (const auto& cluster : clusters_)
        {
            if (space_ids.size() == cluster.space_ids_.size() &&
                std::equal(space_ids.begin(), space_ids.end(), cluster.space_ids_.begin()))
            {
                found = true;
                break;
            }
        }
        if (!found)
        {
            ClusterInfo new_cluster;
            new_cluster.label_ = clusters_.size();
            new_cluster.space_ids_ = space_ids;
            clusters_.push_back(new_cluster);
        }
    }

    // now we have clusters_ with unique space_ids_, we need to find connected regions for each cluster  
    // use BFS to find connected regions  
    vector<bool> visited(sorted_face_in_space_ids_.size(), false);
    for (auto& cluster : clusters_)
    {
        for (int iFace = 0; iFace < sorted_face_in_space_ids_.size(); ++iFace)
        {
            if (visited[iFace]) continue; // already visited  
            if (sorted_face_in_space_ids_[iFace].size() == cluster.space_ids_.size() && 
                std::equal(sorted_face_in_space_ids_[iFace].begin(), sorted_face_in_space_ids_[iFace].end(), cluster.space_ids_.begin()))
            {
                // start a new connected region  
                //cluster.connected_regions_.push_back(cluster.connected_regions_.size());
				cluster.face_ids_.push_back(vector<int>());
                cluster.face_ids_.back().push_back(iFace);
                visited[iFace] = true;
                // BFS to find all connected faces  
                vector<int> queue;
                queue.push_back(iFace);
                while (!queue.empty())
                {
                    int current_face_id = queue.back();
                    queue.pop_back();

					// iterate through all edge-neighboring faces of current_face_id
                    for (auto iFaceNeighbor = base_mesh_->cff_begin(base_mesh_->face_handle(current_face_id));
                        iFaceNeighbor != base_mesh_->cff_end(base_mesh_->face_handle(current_face_id));
                        ++iFaceNeighbor)
                    {
                        int neighbor_face_id = iFaceNeighbor.handle().idx();
						if (visited[neighbor_face_id]) continue; // already visited  
						if (sorted_face_in_space_ids_[neighbor_face_id].size() == cluster.space_ids_.size() &&
                            std::equal(sorted_face_in_space_ids_[neighbor_face_id].begin(), sorted_face_in_space_ids_[neighbor_face_id].end(), cluster.space_ids_.begin()))
						{
							// found a connected face  
							cluster.face_ids_.back().push_back(neighbor_face_id);
							visited[neighbor_face_id] = true;
							queue.push_back(neighbor_face_id);
						}
                    }
                }
            }
        }
    }

}
