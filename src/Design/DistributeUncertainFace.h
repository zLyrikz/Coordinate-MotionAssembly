#pragma once
#include "FaceCluster.h"
#include "Render/RenderElements.h"
#include <OpenMesh/Core/Mesh/PolyMesh_ArrayKernelT.hh>
#include <Eigen/Core>
#include <unordered_set>

using std::vector;
using OpenPolyMesh = OpenMesh::PolyMesh_ArrayKernelT<>;
using MatrixXbool = Eigen::Matrix<bool, Eigen::Dynamic, Eigen::Dynamic>;

// one vertex is in one part(space)
// one face have multiple vertices, so it can be in multiple parts
// when one face is in multiple parts, it is uncertain which part it belongs to
// this class is used to distribute the uncertain faces to different parts
class DistributeUncertainFace
{
public:
	struct PairHash // used for computing hash of a pair<int, int> for unordered_map
	{
		std::size_t operator()(const std::pair<int, int>& p) const {
			return std::hash<int>()(p.first) ^ std::hash<int>()(p.second);
		}
	};
public:
	DistributeUncertainFace(const OpenPolyMesh& _base_mesh, const vector<double>& _face_areas,
		const vector<FaceCluster::ClusterInfo>& _original_clusters, int _num_part);
	~DistributeUncertainFace();

	// plane center is used for finding the main part
	// assume the basemesh is triangle mesh for intersection test
	void Distribute(const Eigen::Vector3d& _plane_center, const std::vector<Eigen::Vector3d>& _part_velocity, RenderElements& _visualize);
	const vector<FaceCluster::ClusterInfo>* GetClusters() const { return &clusters_; }

	// functions that are used to compute the intermediate info

	bool IsClusterContainUncertainFace(const vector<FaceCluster::ClusterInfo>& _cluster) const;

	// --------------------- these functions assume the cluster constains UNCERTAIN faces (space_id size > 1) ---------------------
	void FindNeighborInfo(const vector<FaceCluster::ClusterInfo>& _cluster, MatrixXbool& _adjacent_matrix) const;
	// add up the possibly disconnected part regions
	void ComputePartAreas(const vector<FaceCluster::ClusterInfo>& _cluster, const vector<double>& _face_areas, vector<double>& _part_areas) const;
	void FindPartInClusters(const vector<FaceCluster::ClusterInfo>& _cluster, vector<vector<int>>& _part_in_clusters, vector<int>& _part_main_cluster) const;
	// ------------------------------------------------------------------------------------------------------------------------------ 

	// --------------------- these functions assume the cluster constains ONLY CERTAIN faces (space_id size == 1) ---------------------
	// output: in _neighbor_cluster_facegroup_ids the pair is <neighbor cluster id, neighbor face group id>
	static void FindFaceGroupNeighborInfo(const OpenPolyMesh* _base_mesh, const int& _cluster_id, const int& _face_group, const vector<FaceCluster::ClusterInfo>& _cluster,
		vector<OpenMesh::EdgeHandle>& boundary_edges, std::unordered_set<std::pair<int, int>, PairHash>& _neighbor_cluster_facegroup_ids);
	static void FindFaceGroupNeighborInfo(const OpenPolyMesh* _base_mesh, const int& _cluster_id, const int& _face_group, const vector<FaceCluster::ClusterInfo>& _cluster,
		vector<OpenMesh::EdgeHandle>& boundary_edges, vector<std::pair<int, int>>& _map_edge2neighobr_cluster, std::unordered_set<std::pair<int, int>, PairHash>& _neighbor_cluster_facegroup_ids);
	void FindNeighborInfo_SingleFaceGroup(const int& _cluster_id, const vector<FaceCluster::ClusterInfo>& _cluster, vector<int>& _neighbor_clusters) const;
	// ------------------------------------------------------------------------------------------------------------------------------ 


private:
	void MergeConnectedRegion(FaceCluster::ClusterInfo& _cluster) const;

private:
	const OpenPolyMesh* base_mesh_;
	const vector<double>* face_areas_;
	const vector<FaceCluster::ClusterInfo>* original_clusters_;
	int num_part_; // number of parts

	// intermidiate info
	MatrixXbool adjacent_matrix_; // size = part number x part number, true if two part are adjacent
	vector<double> part_areas_;
	vector<vector<int>> part_in_clusters_; // size = part number, each element is the id of the clusters that this part belongs to
	vector<int> part_main_cluster_; // size = part number, each element is the id of the certaion clusters(space_id==1) that this part belongs to

	// output
	vector<FaceCluster::ClusterInfo> clusters_;
};

