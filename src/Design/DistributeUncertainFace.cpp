#include "DistributeUncertainFace.h"
#include "Utility/HelpFunc.h"
#include <igl/embree/EmbreeIntersector.h>
using std::cout;
using std::endl;
using Eigen::MatrixXd;
using Eigen::MatrixXi;

DistributeUncertainFace::DistributeUncertainFace(const OpenPolyMesh& _base_mesh, const vector<double>& _face_areas,
	const vector<FaceCluster::ClusterInfo>& _original_clusters, int _num_part)
{
	base_mesh_ = &_base_mesh;
	face_areas_ = &_face_areas;
	original_clusters_ = &_original_clusters;
	num_part_ = _num_part;
}

DistributeUncertainFace::~DistributeUncertainFace()
{
}

void DistributeUncertainFace::Distribute(const Eigen::Vector3d& _plane_center, const std::vector<Eigen::Vector3d>& _part_velocity, RenderElements& _visualize)
{
	// ==================================================================
	// given clusters, adjacent matrix, and part areas
	// for the part in the uncertain faces
	// find the smallest area part S, 
	// in the neighbor of part S, find the largest area part L
	// assign all the uncertain faces that contain part S and part L to part S
	// update the clusters, adjacent matrix, and part areas
	// ==================================================================

	clusters_ = *original_clusters_;
	
	while (IsClusterContainUncertainFace(clusters_))
	{
		//cout << "cluster size=" << clusters_.size() << endl;

		// find part in the uncertain faces
		vector<bool> is_part_uncertain(num_part_, false);
		for (const auto& cluster : clusters_)
		{
			if (cluster.space_ids_.size() > 1) // uncertain face
			{
				for (int iPart = 0; iPart < cluster.space_ids_.size(); ++iPart)
				{
					int part_id = cluster.space_ids_[iPart];
					if (part_id >= num_part_)
					{
						cout << "ERROR: DistributeUncertainFace::Distribute: part id out of range!" << endl;
					}
					else
					{
						is_part_uncertain[part_id] = true;
					}
				}
			}
		}
		vector<int> uncertain_parts;
		for (int iPart = 0; iPart < num_part_; ++iPart)
		{
			if (is_part_uncertain[iPart])
			{
				uncertain_parts.push_back(iPart);
			}
		}

		// TODO improve efficiency by only updating part areas and adjacent matrix, rather than recomputing them every time
		ComputePartAreas(clusters_, *face_areas_, part_areas_);
		// find the smallest area part S in the uncertain parts
		int part_s = -1;
		double min_area = std::numeric_limits<double>::max();
		for (int iPart : uncertain_parts)
		{
			if (part_areas_[iPart] < min_area)
			{
				min_area = part_areas_[iPart];
				part_s = iPart;
			}
		}

		// find the largest area part L in the neighbor of part S
		FindNeighborInfo(clusters_, adjacent_matrix_);
		int part_l = -1;
		double max_area = -1.0;
		for (int iPart = 0; iPart < num_part_; ++iPart)
		{
			if (iPart == part_s || !adjacent_matrix_(part_s, iPart) || !is_part_uncertain[iPart]) continue; // not neighbor or same part, nor uncertain part
			if (part_areas_[iPart] > max_area)
			{
				max_area = part_areas_[iPart];
				part_l = iPart;
			}
		}

		// update the clusters by assign all the uncertain faces that contain part S and part L to part S
		FindPartInClusters(clusters_, part_in_clusters_, part_main_cluster_);
		// find the common cluster that contains both part S and part L
		// using part_in_clusters_
		vector<int> common_clusters;
		vector<int> part_s_clusters = part_in_clusters_[part_s];
		vector<int> part_l_clusters = part_in_clusters_[part_l];
		//printf("part S clusters: ");
		//for (int i : part_s_clusters) cout << i << " ";
		//cout << endl;
		//printf("part L clusters: ");
		//for (int i : part_l_clusters) cout << i << " ";
		//cout << endl;
		for (int iCluster : part_s_clusters)
		{
			if (std::find(part_l_clusters.begin(), part_l_clusters.end(), iCluster) != part_l_clusters.end())
			{
				common_clusters.push_back(iCluster);
			}
		}
		//printf("common clusters: ");
		//for (int i : common_clusters) cout << i << " ";
		//cout << endl;
		FaceCluster::ClusterInfo s_new_cluster = clusters_[part_main_cluster_[part_s]];
		for (int iCommon : common_clusters)
		{
			const auto& cluster = clusters_[iCommon];
			if (cluster.space_ids_.size() > 1) // uncertain face
			{
				// give all the uncertain faces that contain part S and part L to part S
				for (int iFaceGroup = 0; iFaceGroup < cluster.face_ids_.size(); ++iFaceGroup)
				{
					s_new_cluster.face_ids_.push_back(cluster.face_ids_[iFaceGroup]);
				}
			}
			else
			{
				cout << "ERROR: DistributeUncertainFace::Distribute: found certain face in uncertain face cluster!" << endl;
			}
		}

		// update clusters_
		clusters_[part_main_cluster_[part_s]] = s_new_cluster; // update the main cluster of part S
		// remove the common clusters from clusters_
		std::sort(common_clusters.begin(), common_clusters.end(), std::greater<int>());
		for (int iCommon : common_clusters)
		{
			clusters_.erase(clusters_.begin() + iCommon);
		}
	}

	// ==================================================================
	// after distribution, all clusters have only one space_id
	// because several face regions assigned to one part, they may be connected, but stored in different face_ids_ in the cluster	
	// now we merge the face_ids_ that are connected
	// ==================================================================
	for (auto& cluster : clusters_)
	{
		if (cluster.space_ids_.size() > 1) // uncertain face
		{
			cout << "ERROR: DistributeUncertainFace::Distribute: found uncertain face in final clusters!" << endl;
			continue;
		}
		if (cluster.face_ids_.size() <= 1) continue; // no need to merge

		// $$$$$$$$$$$$$$ print the region number before merge
		cout << "cluster label: " << cluster.label_ << ", face_ids_ size before merge: " << cluster.face_ids_.size() << endl;

		MergeConnectedRegion(cluster); // merge the connected regions in the cluster

		// $$$$$$$$$$$$$$ print the region number after merge
		cout << "cluster label: " << cluster.label_ << ", face_ids_ size after merge: " << cluster.face_ids_.size() << endl;
	}

	// ==================================================================
	// when a cluster has more than one face_ids_, it means that the faces are disconnected
	// we find the main region, and then merge the other regions to its neighboring regions
	// ==================================================================

	// initialize the intersector
	igl::embree::EmbreeIntersector intersector;
	Eigen::MatrixXd basemesh_V;
	Eigen::MatrixXi basemesh_F;
	PolyMesh2Matrix(*base_mesh_, basemesh_V, basemesh_F);
	//intersector.init(basemesh_V, basemesh_F, true); // true for static geometry
	Eigen::MatrixXf basemesh_V_float = basemesh_V.cast<float>();
	intersector.init(basemesh_V_float, basemesh_F, true); // true for static geometry

	if (1)
	{
		for (int iCluster = 0; iCluster < clusters_.size(); ++iCluster)
		{
			// ------------------------------------------------------------------------------------------
			// find the main region for each cluster
			// 
			// method 1
			// given velocity info of each part, intersect the ray[origin = center, direction = velocity] with the base mesh
			// the region that contains the intersection face is the main region of the original cluster
			// 
			// method 2 (not good)
			// if original_cluster has more than one face_ids_, the main region in the original cluster is:
			// for each vertex in the group, line[vertex,center] does not intersect with base mesh in the middle
			// then for the current cluster, the connected region that contains the main region of the original cluster is the main region

			// ------------------------------------------------------------------------------------------
			int choose_method = 1;

			auto& cluster = clusters_[iCluster];
			if (cluster.face_ids_.size() <= 1) continue; // no need to merge
			
			int main_region_id = -1; // id of the main region in the current cluster
			if (choose_method == 1)
			{
				assert(cluster.space_ids_.size() == 1); // should be certain face

				// check if the ray [center, velocity] intersects with the base mesh
				const int& part_id = cluster.space_ids_[0];
				const Eigen::Vector3d& velocity = _part_velocity[part_id];
				igl::Hit first_hit;
				intersector.intersectRay(_plane_center.cast<float>(), velocity.cast<float>(), first_hit);

				// debug
				if (0)
				{
					Eigen::Vector3d hit_pos = _plane_center + first_hit.t * velocity; // hit position on the line
					_visualize.AddPoint(hit_pos, Eigen::Vector3d(1.0, 0.0, 0.0));

					// add the hit face vertces to the visualization
					// convert basemesh_V.row(basemesh_F(first_hit.id, 0)).transpose() to Eigen::Vector3d
					Eigen::Vector3d hit_vertex_0 = basemesh_V.row(basemesh_F(first_hit.id, 0)).transpose();
					Eigen::Vector3d hit_vertex_1 = basemesh_V.row(basemesh_F(first_hit.id, 1)).transpose();
					Eigen::Vector3d hit_vertex_2 = basemesh_V.row(basemesh_F(first_hit.id, 2)).transpose();
					_visualize.AddPoint(hit_vertex_0, Eigen::Vector3d(1.0, 0.0, 0.0));
					_visualize.AddPoint(hit_vertex_1, Eigen::Vector3d(1.0, 0.0, 0.0));
					_visualize.AddPoint(hit_vertex_2, Eigen::Vector3d(1.0, 0.0, 0.0));
				}


				const int& hit_face_id = first_hit.id;
				if (hit_face_id < 0) // no intersection
				{
					cout << "DistributeUncertainFace::Distribute: no intersection found for part " << part_id << " in cluster " << iCluster << endl;
				}
				else
				{
					bool is_main_region_found = false;
					for (int iGroup = 0; iGroup < cluster.face_ids_.size(); ++iGroup)
					{
						const auto& face_group = cluster.face_ids_[iGroup];

						// check if the hit face is in the face group
						for (int iFace = 0; iFace < face_group.size(); ++iFace)
						{
							if (face_group[iFace] == hit_face_id)
							{
								is_main_region_found = true; // found the main region
								break;
							}
						}

						if (is_main_region_found)
						{
							main_region_id = iGroup; // found the main region in the current cluster
							break;
						}
					}
					if (!is_main_region_found)
					{
						cout << "DistributeUncertainFace::Distribute: no main region found for cluster " << iCluster << endl;
					}
					else
					{
						//cout << "main region found in the current cluster, size = " << cluster.face_ids_[main_region_id].size() << endl;
					}
				}
			}
			else if (choose_method == 2)
			{

				// find the corresponding cluster in the original clusters (same label)
				int current_label = cluster.label_;
				int original_cluster_index = -1;
				for (int i = 0; i < original_clusters_->size(); ++i)
				{
					if ((*original_clusters_)[i].label_ == current_label)
					{
						original_cluster_index = i;
						break;
					}
				}
				const auto& original_cluster = (*original_clusters_)[original_cluster_index];

				assert(original_cluster.space_ids_.size() == 1); // should be certain face
				assert(original_cluster.space_ids_[0] == cluster.space_ids_[0]); // should be the same part

				// find main region in the original cluster
				const vector<int>* main_region_original = &original_cluster.face_ids_[0]; // initialization
				if (original_cluster.face_ids_.size() > 1)
				{
					Eigen::Vector3d center = _plane_center; // use the plane center as the center

					bool is_main_region_found = false;

					for (int iGroup = 0; iGroup < original_cluster.face_ids_.size(); ++iGroup)
					{
						const auto& face_group = original_cluster.face_ids_[iGroup];
						bool is_main_region = true;


						// check if the line [vertex, center] intersects with base mesh in the middle
						int check_face_number = 2;// check all vertices from only a few faces in the group should be enough
						if (face_group.size() < check_face_number) {
							check_face_number = face_group.size(); // if the group has less faces, check all of them
						}
						for (int check_face_id = 0; check_face_id < check_face_number; ++check_face_id)
						{
							// for each vertex in the face, check if the line [vertex, center] intersects with base mesh in the middle
							for (auto fv_it = base_mesh_->cfv_ccwiter(base_mesh_->face_handle(face_group[check_face_id])); fv_it.is_valid(); ++fv_it)
							{
								int vertex_id = (*fv_it).idx();
								const auto& vertex_pos_openmesh = base_mesh_->point(base_mesh_->vertex_handle(vertex_id));
								Eigen::Vector3d vertex_pos(vertex_pos_openmesh[0], vertex_pos_openmesh[1], vertex_pos_openmesh[2]);

								igl::Hit first_hit;
								intersector.intersectRay(center.cast<float>(), (vertex_pos - center).cast<float>(), first_hit, 0.0, 1.0);
								Eigen::Vector3d hit_pos = center + first_hit.t * (vertex_pos - center); // hit position on the line
								if ((hit_pos - vertex_pos).norm() > 1e-5)
								{
									// the line intersects with the base mesh in the middle
									is_main_region = false;
									break; // no need to check other vertices
								}
							}
						}

						if (is_main_region)
						{
							main_region_original = &face_group; // found the main region
							is_main_region_found = true;
							break; // found the main region
						}
					}
					

					if (!is_main_region_found)
					{
						cout << "!!!!!!!!!!!!ERROR!!!!!!!!!!!!!!!!!!!!!!: DistributeUncertainFace::Distribute: no main region found!" << endl;
						cout << "										original_cluster.face_ids_ size =" << original_cluster.face_ids_.size() << endl;
						cout << "										original_cluster.space_ids_[0] = " << original_cluster.space_ids_[0] << endl;
						cout << "										cluster number = " << iCluster << endl;
					}
					else
					{
						cout << "main region found in the original cluster, size = " << main_region_original->size() << endl;
						cout << "										original_cluster.face_ids_ size =" << original_cluster.face_ids_.size() << endl;
						cout << "										original_cluster.space_ids_[0] = " << original_cluster.space_ids_[0] << endl;
						cout << "										cluster number = " << iCluster << endl;
					}
				}

				// find the main region in the current cluster
				// by checking whether a region shares at least one common face with the main region in the original cluster		
				std::unordered_set<int> main_region_original_set(main_region_original->cbegin(), main_region_original->cend());
				for (int iGroup = 0; iGroup < cluster.face_ids_.size(); ++iGroup)
				{
					const auto& face_group = cluster.face_ids_[iGroup];
					//if (face_group.size() == 0) continue; // empty group
					bool found = false;
					for (int iFace = 0; iFace < face_group.size(); ++iFace)
					{
						if (main_region_original_set.find(face_group[iFace]) != main_region_original_set.end())
						{
							found = true;
							main_region_id = iGroup; // found the main region in the current cluster
							break;
						}
					}
					if (found)
					{
						break;
					}
				}
			}


			// -------------------------------------------------------------------------------------------
			// move the main region to the first face_ids_ group
			// -------------------------------------------------------------------------------------------
			if (main_region_id == -1)
			{
				cout << "!!!!!!!!!!!!ERROR!!!!!!!!!!!!!!!!!!!!!!: DistributeUncertainFace::Distribute: no main region found in the current cluster!" << endl;
				continue; // skip this cluster
			}
			if (main_region_id != 0) // if the main region is not the first group, move it to the first group
			{
				std::swap(cluster.face_ids_[0], cluster.face_ids_[main_region_id]);
				main_region_id = 0; // update the main region id
			}


			// ------------------------------------------------------------------------------------------
			// merge the other regions to its neighboring regions
			// ------------------------------------------------------------------------------------------

			for (int iGroup = cluster.face_ids_.size() - 1; iGroup >= 1; --iGroup)// iterating backwards to avoid invalidating the iterator when using erase
			{
				const auto& face_group = cluster.face_ids_[iGroup];
				if (face_group.size() == 0) continue; // empty group

				vector<OpenMesh::EdgeHandle> boundary_edges;
				std::unordered_set<std::pair<int, int>, PairHash> neighbor_cluster_facegroup_ids;// pair is <neighbor cluster id, neighbor face group id>
				FindFaceGroupNeighborInfo(base_mesh_, iCluster, iGroup, clusters_, boundary_edges, neighbor_cluster_facegroup_ids);
				// the following code is integrated into FindFaceGroupNeighborInfo
				if (0)
				{
					// 1. To find boundary half edges of the face group, we check whether an edge is visited only once in the face group
					std::unordered_map<OpenMesh::EdgeHandle, int> edge_count;
					for (const auto& face_id : face_group)
					{
						auto face_handle = base_mesh_->face_handle(face_id);
						for (auto he_it = base_mesh_->cfh_begin(face_handle); he_it.is_valid(); ++he_it)
						{
							OpenMesh::EdgeHandle edge_handle = base_mesh_->edge_handle(*he_it);
							edge_count[edge_handle]++;// if edge_handle is not in the map, the default is 0, and then it will be added with value 1
						}
					}
					// find the boundary edges
					for (const auto& edge_pair : edge_count)
					{
						if (edge_pair.second == 1) // boundary edge
						{
							boundary_edges.push_back(edge_pair.first);
						}
					}

					// 2. for each boundary edge, find the neighboring face group in the cluster
					//struct PairHash {
					//	std::size_t operator()(const std::pair<int, int>& p) const {
					//		return std::hash<int>()(p.first) ^ std::hash<int>()(p.second);
					//	}
					//};
					// build a map that input is face id, output is the cluster id and face_id in the cluster
					std::unordered_map<int, std::pair<int, int>> face_to_cluster_map; // face id -> (cluster id, face id in the cluster)		
					for (int jCluster = 0; jCluster < clusters_.size(); ++jCluster)// notice that iCluster is used in the outer loop, so we use jCluster here
					{
						const auto& cluster_j = clusters_[jCluster];
						for (int jGroup = 0; jGroup < cluster_j.face_ids_.size(); ++jGroup) // notice that jGroup is used in the inner loop, so we use jGroup here
						{
							const auto& face_group = cluster_j.face_ids_[jGroup];
							for (int iFace = 0; iFace < face_group.size(); ++iFace)
							{
								int face_id = face_group[iFace];
								face_to_cluster_map[face_id] = std::make_pair(jCluster, jGroup);
							}
						}
					}
					for (int iEdge = 0; iEdge < boundary_edges.size(); ++iEdge)
					{
						const OpenMesh::EdgeHandle& edge_handle = boundary_edges[iEdge];
						auto heh = base_mesh_->halfedge_handle(edge_handle, 0); // get one halfedge of the edge
						auto face_handle_1 = base_mesh_->face_handle(heh); // get the face handle of the halfedge
						auto face_handle_2 = base_mesh_->opposite_face_handle(heh); // get the opposite face handle

						int cluster_id_1 = -1, cluster_id_2 = -1;
						int face_id_1 = -1, face_id_2 = -1;
						// find the cluster id and face id in the cluster for face_handle_1
						if (face_handle_1.is_valid())
						{
							auto face_id = face_handle_1.idx();
							if (face_to_cluster_map.find(face_id) != face_to_cluster_map.end())
							{
								cluster_id_1 = face_to_cluster_map[face_id].first;
								face_id_1 = face_to_cluster_map[face_id].second;
							}
						}
						if (face_handle_2.is_valid())
						{
							auto face_id = face_handle_2.idx();
							if (face_to_cluster_map.find(face_id) != face_to_cluster_map.end())
							{
								cluster_id_2 = face_to_cluster_map[face_id].first;
								face_id_2 = face_to_cluster_map[face_id].second;
							}
						}
						// find the one that is not the current cluster and current face group
						int neighbor_cluster_id = -1, neighbor_face_id = -1; // neighbor cluster id and face id in the cluster
						bool neighbor_id_is1 = false;
						bool neighbor_id_is2 = false;
						if (cluster_id_1 != -1 && face_id_1 != -1)
						{
							if (cluster_id_1 == iCluster && face_id_1 == iGroup)
							{
							}
							else
							{
								neighbor_id_is1 = true; // neighbor id is from cluster_id_1
								neighbor_cluster_id = cluster_id_1;
								neighbor_face_id = face_id_1;
							}
						}
						if (cluster_id_2 != -1 && face_id_2 != -1)
						{
							if (cluster_id_2 == iCluster && face_id_2 == iGroup)
							{
							}
							else
							{
								neighbor_id_is2 = true; // neighbor id is from cluster_id_2
								neighbor_cluster_id = cluster_id_2;
								neighbor_face_id = face_id_2;
							}
						}
						assert(neighbor_id_is1 || neighbor_id_is2); // at least one neighbor id should be valid
						assert(!(neighbor_id_is1 && neighbor_id_is2)); // only one neighbor id should be valid

						neighbor_cluster_facegroup_ids.insert(std::make_pair(neighbor_cluster_id, neighbor_face_id));

					} // end of for each boundary edge
				}

				// 1. compute the region areas and merge the face group to the smallest area neighbor
				// 2. call MergeConnectedRegion for the merged cluster
				int choose_connect_method = 1;
				if (choose_connect_method == 1)
				{
					// just use some random ONE the neighboring face group in the cluster to merge to

					if (neighbor_cluster_facegroup_ids.size() == 0)
					{
						cout << "!!!!!!!!!!!!!!!!!!!ERROR!!!!!!!!!!!!!!!!!!! DistributeUncertainFace::Distribute: no neighbor face group found for the current face group!" << endl;
						continue; // skip this face group
					}

					// use the first one in the neighbor face group
					auto it = neighbor_cluster_facegroup_ids.begin();
					int neighbor_cluster_id = it->first; // the cluster id of the neighbor face group
					int neighbor_face_id = it->second; // the face id in the neighbor cluster
					// merge the face group to the neighbor face group
					auto& neighbor_cluster = clusters_[neighbor_cluster_id];
					// insert the face group to the neighbor cluster
					neighbor_cluster.face_ids_[neighbor_face_id].insert(
						neighbor_cluster.face_ids_[neighbor_face_id].end(),
						face_group.begin(), face_group.end()
					);


					// remove the face group from the current cluster
					cluster.face_ids_.erase(cluster.face_ids_.begin() + iGroup);
					
				}
				else if (choose_connect_method == 2) // not finished; too complex
				{
					// find the smallest area neighbor face group
					// TODO to compute the region areas and merge the face group to the smallest area neighbor


				} // end of for each face group in the cluster

			}

			assert(cluster.face_ids_.size() == 1);

		}

	}
	
}

void DistributeUncertainFace::FindNeighborInfo(const vector<FaceCluster::ClusterInfo>& _cluster, MatrixXbool& _adjacent_matrix) const
{
	_adjacent_matrix.resize(num_part_, num_part_);
	_adjacent_matrix.setZero();
	for (int i = 0; i < _cluster.size(); ++i)
	{
		const auto& cluster = _cluster[i];
		for (int iPart = 0; iPart < cluster.space_ids_.size(); ++iPart)
		{
			for (int jPart = iPart + 1; jPart < cluster.space_ids_.size(); ++jPart)
			{
				int part_i = cluster.space_ids_[iPart];
				int part_j = cluster.space_ids_[jPart];
				if (part_i >= num_part_ || part_j >= num_part_)
				{
					cout << "ERROR: DistributeUncertainFace::FindNeighborInfo: part id out of range!" << endl;
				}
				_adjacent_matrix(part_i, part_j) = true;
				_adjacent_matrix(part_j, part_i) = true; // undirected graph
			}
		}
	}

}

void DistributeUncertainFace::ComputePartAreas(const vector<FaceCluster::ClusterInfo>& _cluster, const vector<double>& _face_areas, vector<double>& _part_areas) const
{
	_part_areas.clear();
	_part_areas.resize(num_part_, 0.0);
	for (int i = 0; i < _cluster.size(); ++i)
	{
		const auto& cluster = _cluster[i];
		if (cluster.space_ids_.size() == 1)
		{
			double face_area = 0.0;
			for (int j = 0; j < cluster.face_ids_.size(); ++j)
			{
				for (int k = 0; k < cluster.face_ids_[j].size(); ++k)
				{
					int face_id = cluster.face_ids_[j][k];
					if (face_id >= _face_areas.size())
					{
						cout << "ERROR: DistributeUncertainFace::ComputePartAreas: face id out of range!" << endl;
						continue;
					}
					face_area += _face_areas[face_id];
				}
			}

			int part_id = cluster.space_ids_[0];
			if (part_id >= num_part_)
			{
				cout << "ERROR: DistributeUncertainFace::ComputePartAreas: part id out of range!" << endl;
			}
			else
			{
				_part_areas[part_id] += face_area;
			}
		}		
	}

}

void DistributeUncertainFace::FindPartInClusters(const vector<FaceCluster::ClusterInfo>& _cluster, vector<vector<int>>& _part_in_clusters, vector<int>& _part_main_cluster) const
{
	_part_in_clusters.clear();
	_part_main_cluster.clear();
	_part_in_clusters.resize(num_part_);
	_part_main_cluster.resize(num_part_, -1); // -1 means no main cluster
	for (int i = 0; i < _cluster.size(); ++i)
	{
		const auto& cluster = _cluster[i];
		for (int j = 0; j < cluster.space_ids_.size(); ++j)
		{
			int part_id = cluster.space_ids_[j];
			if (part_id >= num_part_)
			{
				cout << "ERROR: DistributeUncertainFace::FindPartInClusters: part id out of range!" << endl;
				continue;
			}
			_part_in_clusters[part_id].push_back(i);
			if (cluster.space_ids_.size() == 1) // certain face
			{

				_part_main_cluster[part_id] = i;
			}
		}
	}
}

bool DistributeUncertainFace::IsClusterContainUncertainFace(const vector<FaceCluster::ClusterInfo>& _cluster) const
{
	for (const auto& cluster : _cluster)
	{
		if (cluster.space_ids_.size() > 1) // uncertain face
		{
			return true;
		}
	}
	return false;
}

void DistributeUncertainFace::FindFaceGroupNeighborInfo(const OpenPolyMesh* _base_mesh, const int& _cluster_id, const int& _face_group, const vector<FaceCluster::ClusterInfo>& _cluster,
	vector<OpenMesh::EdgeHandle>& boundary_edges, std::unordered_set<std::pair<int, int>, PairHash>& neighbor_cluster_facegroup_ids)
{
	vector<std::pair<int, int>> not_used_map_edge2cluster;
	FindFaceGroupNeighborInfo(_base_mesh, _cluster_id, _face_group, _cluster, boundary_edges, not_used_map_edge2cluster, neighbor_cluster_facegroup_ids);
}

void DistributeUncertainFace::FindFaceGroupNeighborInfo(const OpenPolyMesh* _base_mesh, const int& _cluster_id, const int& _face_group, const vector<FaceCluster::ClusterInfo>& _cluster, 
	vector<OpenMesh::EdgeHandle>& boundary_edges, vector<std::pair<int, int>>& _map_edge2neighobr_cluster, std::unordered_set<std::pair<int, int>, PairHash>& neighbor_cluster_facegroup_ids)
{
	// 1. find boundary half edges of the face group
	// 2. for each boundary edge, find ALL the neighboring face group in the cluster
	boundary_edges.clear();
	_map_edge2neighobr_cluster.clear();
	neighbor_cluster_facegroup_ids.clear();

	const int iCluster = _cluster_id;
	const int iGroup = _face_group;

	const auto& face_group = _cluster[_cluster_id].face_ids_[_face_group];
	if (face_group.size() == 0) return; // empty group

	// 1. To find boundary half edges of the face group, we check whether an edge is visited only once in the face group
	std::unordered_map<OpenMesh::EdgeHandle, int> edge_count;
	for (const auto& face_id : face_group)
	{
		auto face_handle = _base_mesh->face_handle(face_id);
		for (auto he_it = _base_mesh->cfh_begin(face_handle); he_it.is_valid(); ++he_it)
		{
			OpenMesh::EdgeHandle edge_handle = _base_mesh->edge_handle(*he_it);
			edge_count[edge_handle]++;// if edge_handle is not in the map, the default is 0, and then it will be added with value 1
		}
	}
	// find the boundary edges
	for (const auto& edge_pair : edge_count)
	{
		if (edge_pair.second == 1) // boundary edge
		{
			boundary_edges.push_back(edge_pair.first);
		}
	}

	// 2. for each boundary edge, find the neighboring face group in the cluster
	//struct PairHash {
	//	std::size_t operator()(const std::pair<int, int>& p) const {
	//		return std::hash<int>()(p.first) ^ std::hash<int>()(p.second);
	//	}
	//};
	// build a map that input is face id, output is the cluster id and face_id in the cluster
	std::unordered_map<int, std::pair<int, int>> face_to_cluster_map; // face id -> (cluster id, face id in the cluster)		
	for (int jCluster = 0; jCluster < _cluster.size(); ++jCluster)// notice that iCluster is used , so we use jCluster here
	{
		const auto& cluster_j = _cluster[jCluster];
		for (int jGroup = 0; jGroup < cluster_j.face_ids_.size(); ++jGroup) // notice that jGroup is used in the inner loop, so we use jGroup here
		{
			const auto& face_group = cluster_j.face_ids_[jGroup];
			for (int iFace = 0; iFace < face_group.size(); ++iFace)
			{
				int face_id = face_group[iFace];
				face_to_cluster_map[face_id] = std::make_pair(jCluster, jGroup);
			}
		}
	}
	_map_edge2neighobr_cluster.resize(boundary_edges.size(), std::pair{-1,-1});
	for (int iEdge = 0; iEdge < boundary_edges.size(); ++iEdge)
	{
		const OpenMesh::EdgeHandle& edge_handle = boundary_edges[iEdge];
		auto heh = _base_mesh->halfedge_handle(edge_handle, 0); // get one halfedge of the edge
		auto face_handle_1 = _base_mesh->face_handle(heh); // get the face handle of the halfedge
		auto face_handle_2 = _base_mesh->opposite_face_handle(heh); // get the opposite face handle

		int cluster_id_1 = -1, cluster_id_2 = -1;
		int face_id_1 = -1, face_id_2 = -1;
		// find the cluster id and face id in the cluster for face_handle_1
		if (face_handle_1.is_valid())
		{
			auto face_id = face_handle_1.idx();
			if (face_to_cluster_map.find(face_id) != face_to_cluster_map.end())
			{
				cluster_id_1 = face_to_cluster_map[face_id].first;
				face_id_1 = face_to_cluster_map[face_id].second;
			}
			else
			{
				cout << "ERROR: DistributeUncertainFace::FindFaceGroupNeighborInfo: face id " << face_id << " not found in the face_to_cluster_map!" << endl;
				//continue; // skip this edge if the face id is not found
			}
		}
		if (face_handle_2.is_valid())
		{
			auto face_id = face_handle_2.idx();
			if (face_to_cluster_map.find(face_id) != face_to_cluster_map.end())
			{
				cluster_id_2 = face_to_cluster_map[face_id].first;
				face_id_2 = face_to_cluster_map[face_id].second;
			}
			else
			{
				cout << "ERROR: DistributeUncertainFace::FindFaceGroupNeighborInfo: face id " << face_id << " not found in the face_to_cluster_map!" << endl;
				//continue; // skip this edge if the face id is not found
			}
		}
		// find the one that is not the current cluster and current face group
		int neighbor_cluster_id = -1, neighbor_face_id = -1; // neighbor cluster id and face id in the cluster
		bool neighbor_id_is1 = false;
		bool neighbor_id_is2 = false;
		if (cluster_id_1 != -1 && face_id_1 != -1)
		{
			if (cluster_id_1 == iCluster && face_id_1 == iGroup)
			{
			}
			else
			{
				neighbor_id_is1 = true; // neighbor id is from cluster_id_1
				neighbor_cluster_id = cluster_id_1;
				neighbor_face_id = face_id_1;
			}
		}
		if (cluster_id_2 != -1 && face_id_2 != -1)
		{
			if (cluster_id_2 == iCluster && face_id_2 == iGroup)
			{
			}
			else
			{
				neighbor_id_is2 = true; // neighbor id is from cluster_id_2
				neighbor_cluster_id = cluster_id_2;
				neighbor_face_id = face_id_2;
			}
		}
		//assert(neighbor_id_is1 || neighbor_id_is2); // at least one neighbor id should be valid; this is not true for open mesh with boundary
		assert(!(neighbor_id_is1 && neighbor_id_is2)); // only one neighbor id should be valid

		if (!neighbor_id_is1 && !neighbor_id_is2)
		{
			// DistributeUncertainFace::FindFaceGroupNeighborInfo: no neighbor id found for edge " << edge_handle.idx() << endl;
			continue; // skip this edge if no neighbor id is found
		}
		neighbor_cluster_facegroup_ids.insert(std::make_pair(neighbor_cluster_id, neighbor_face_id));

		_map_edge2neighobr_cluster[iEdge] = std::make_pair(neighbor_cluster_id, neighbor_face_id); // store the neighbor cluster id and face id in the cluster
	} // end of for each boundary edge
}

void DistributeUncertainFace::FindNeighborInfo_SingleFaceGroup(const int& _cluster_id, const vector<FaceCluster::ClusterInfo>& _cluster, vector<int>& _neighbor_clusters) const
{
	// call FindFaceGroupNeighborInfo with _face_group = 0
	vector<OpenMesh::EdgeHandle> boundary_edges;
	std::unordered_set<std::pair<int, int>, PairHash> neighbor_cluster_facegroup_ids;
	FindFaceGroupNeighborInfo(base_mesh_, _cluster_id, 0, _cluster, boundary_edges, neighbor_cluster_facegroup_ids);

	// arrange neighbors
	_neighbor_clusters.clear();
	for (const auto& neighbor_pair : neighbor_cluster_facegroup_ids)
	{
		int neighbor_cluster_id = neighbor_pair.first;
		if (neighbor_cluster_id == _cluster_id) continue; // skip the current cluster
		_neighbor_clusters.push_back(neighbor_cluster_id);
	}
}

void DistributeUncertainFace::MergeConnectedRegion(FaceCluster::ClusterInfo& _cluster) const
{
	// first collect all the faces in one vector, then use BFS to find connected regions
	vector<int> all_faces;
	for (const auto& face_group : _cluster.face_ids_)
	{
		all_faces.insert(all_faces.end(), face_group.begin(), face_group.end());
	}

	//// for debug check whether all_faces have duplicates
	//std::unordered_set<int> unique_faces(all_faces.begin(), all_faces.end());
	//if (unique_faces.size() != all_faces.size())
	//{
	//	cout << "ERROR: DistributeUncertainFace::MergeConnectedRegion: found duplicate faces in the cluster!" << endl;
	//	return; // exit the function
	//}

	vector<int> map_basemesh2all_faces(base_mesh_->n_faces(), -1);
	for (int iFace = 0; iFace < all_faces.size(); ++iFace)
	{
		map_basemesh2all_faces[all_faces[iFace]] = iFace;
	}

	vector<bool> visited(all_faces.size(), false);
	_cluster.face_ids_.clear(); // clear the old face_ids_
	for (int iFace = 0; iFace < all_faces.size(); ++iFace)
	{
		if (visited[iFace]) continue; // already visited
		// start a new connected region
		_cluster.face_ids_.push_back(vector<int>());
		_cluster.face_ids_.back().push_back(all_faces[iFace]);
		visited[iFace] = true;
		// BFS to find all connected faces
		vector<int> queue;
		queue.push_back(iFace);
		while (!queue.empty())
		{
			int current_face_id = all_faces[queue.back()];
			queue.pop_back();
			// iterate through all edge-neighboring faces of current_face_id
			for (auto iFaceNeighbor = base_mesh_->cff_begin(base_mesh_->face_handle(current_face_id));
				iFaceNeighbor != base_mesh_->cff_end(base_mesh_->face_handle(current_face_id));
				++iFaceNeighbor)
			{
				int neighbor_face_id = iFaceNeighbor.handle().idx();
				int neighbor_face_id_in_all_faces = map_basemesh2all_faces[neighbor_face_id];
				if (neighbor_face_id_in_all_faces == -1) continue; // not in the all_faces

				if (visited[neighbor_face_id_in_all_faces]) continue; // already visited  
				// found a connected face
				_cluster.face_ids_.back().push_back(all_faces[neighbor_face_id_in_all_faces]);
				visited[neighbor_face_id_in_all_faces] = true;
				queue.push_back(neighbor_face_id_in_all_faces); // push the neighbor face id in the queue
			}
		}
	}
}
