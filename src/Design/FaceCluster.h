#pragma once
#include <OpenMesh/Core/Mesh/PolyMesh_ArrayKernelT.hh>
#include <Eigen/Core>
// input basemesh, and face_in_space_ids_ from SpacePartition
// cluster the edge connected face of the same space_ids_
using std::vector;
using OpenPolyMesh = OpenMesh::PolyMesh_ArrayKernelT<>;

class FaceCluster
{
public:
	// a group of faces with same space_ids_ in base mesh
	struct ClusterInfo
	{
		int label_; // the id of the cluster (label is the same iff space_ids_ is the same)
		vector<int> space_ids_; // the ids of the spaces that this cluster belongs to (the space ids are from SpacePartition)
		
		// same space_ids_ may have multiple connected regions, we store them in different vector<int>
		//vector<int> connected_regions_;
		vector<vector<int>> face_ids_; // the ids of each connected_regions of this cluster
	};

public:
	FaceCluster(const vector<vector<int>>& _face_in_space_ids, const OpenPolyMesh& _base_mesh);
	~FaceCluster();

	void FindClusters();

	const vector<ClusterInfo>* GetClusters() const { return &clusters_; }

private:
	// input
	vector<vector<int>> sorted_face_in_space_ids_;// with order of the inner vector<int> sorted
	const OpenPolyMesh* base_mesh_;

	// computed info
	vector<ClusterInfo> clusters_;
};

