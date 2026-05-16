#pragma once
#include <OpenMesh/Core/Mesh/PolyMesh_ArrayKernelT.hh>
#include "FaceCluster.h"
#include <vector>
#include <unordered_map>
#include <string>
using std::vector;
using std::array;

class SplitMeshEdge {
public:
    using OpenPolyMesh = OpenMesh::PolyMesh_ArrayKernelT<>;
    using EdgeHandle = OpenPolyMesh::EdgeHandle;
    using HalfedgeHandle = OpenPolyMesh::HalfedgeHandle;
    using FaceHandle = OpenPolyMesh::FaceHandle;
    using VertexHandle = OpenPolyMesh::VertexHandle;
    using Point = OpenPolyMesh::Point;

    SplitMeshEdge(const OpenPolyMesh& _original_mesh);

	// this split add one edge by splitting the middle edge of the key contact pair
    void SplitMiddleEdge(const array<int, 2>& _one_key_contact_pair, const std::vector<FaceCluster::ClusterInfo>& orig_clusters, std::vector<FaceCluster::ClusterInfo>& _out, OpenPolyMesh& _remeshed);

    // actually we need
	// this is to split edges, so that has at least 4 contact edges for each key contact pair
    void RedistributeRemesh(const vector<array<int, 2>>& _key_contact_pairs, const std::vector<FaceCluster::ClusterInfo>& orig_clusters, std::vector<FaceCluster::ClusterInfo>& _out, OpenPolyMesh& _remeshed);
	// mostly copy from above, but only for one key contact pair
    void RedistributeRemesh(const array<int, 2>& _one_key_contact_pair, const std::vector<FaceCluster::ClusterInfo>& orig_clusters, std::vector<FaceCluster::ClusterInfo>& _out, OpenPolyMesh& _remeshed);

    // a demo function
	void SplitEveryEdgeInMiddle(const std::vector<EdgeHandle>& _edge_chain, const std::vector<FaceCluster::ClusterInfo>& orig_clusters, std::vector<FaceCluster::ClusterInfo>& _out, OpenPolyMesh& _remeshed);

private:
    std::unordered_map<int, std::vector<int>> splitEdgesAndMapFaces(const std::vector<EdgeHandle>& _edge_chain, OpenPolyMesh& _mesh) const;


    static std::string makeFaceSignature(const OpenPolyMesh& mesh, FaceHandle fh);

    // Map face_clusters_distributed index to the remeshed mesh
    // orig_mesh: original mesh before remesh
    // orig_clusters: clusters on original mesh
    // Returns: clusters mapped to remeshed mesh
    static std::vector<FaceCluster::ClusterInfo> mapClusters(
        const OpenPolyMesh& orig_mesh,
        const OpenPolyMesh& remeshed,
        const std::vector<FaceCluster::ClusterInfo>& orig_clusters,
        const std::unordered_map<int, std::vector<int>>& subdiv_map);

private:
    const OpenPolyMesh& original_mesh_;
    std::vector<EdgeHandle> edge_chain_;

	OpenPolyMesh remeshed_mesh_;
};