#pragma once

#include "FaceCluster.h"
#include "Modeling/PartGraph.h"
#include "Render/RenderElements.h"
#include <vector>
#include <Eigen/Core>
#include <OpenMesh/Core/Mesh/PolyMesh_ArrayKernelT.hh>
#include <unordered_set>
using std::unordered_set;
typedef OpenMesh::PolyMesh_ArrayKernelT<>  OpenPolyMesh;
using std::vector;

// NOT FINISHED!!!!!!!!!!!!!!!!!!!!
// this is another version of RedistributeFaces class
// this is to adding joints between parts by swapping face colors of the base mesh

class TopologyDesign
{
public:
	// Notice that we may remesh the base mesh before redistribution!
	TopologyDesign(OpenPolyMesh& _base_mesh, const vector<FaceCluster::ClusterInfo>& _original_face_cluster,
		const vector<array<int, 2>>& _key_contact_pairs, const PartGraph& _part_graph);
	~TopologyDesign() = default;

	// NOT FINISHED!!!!!!!!!!!!!!!!!!!!
	// copy from RedistributeBySwap_1Ring_TwoSides_Refined
	// previous method checks normal dot penrose normal, which is not correct
	// this is the refined version
	// make n1*penrose_tangent and n2*penrose_tangent have different signs
	// and make n_a*penrose_normal / n_a*penrose_tangent > n_b*penrose_normal / n_b*penrose_tangent (for when n_a*penrose_tangent > 0 and n_b*penrose_tangent < 0)
	void Redistribute_4keys(vector<FaceCluster::ClusterInfo>& _redistributed, vector<vector<OpenMesh::EdgeHandle>>& _key_edges, 
		RenderElements* _render = nullptr, bool _debug = false);

private:
	// copy from RedistributeFaces
	// how parallel is edge and relative_velocity
	// use abs(cos theta)
	// the larger the better
	double EdgeMeasure(const Eigen::Vector3d& _edge_point1, const Eigen::Vector3d& _edge_point2,
		const Eigen::Vector3d& _relative_velocity) const;

	void FindBestEdge(const unordered_set<OpenMesh::EdgeHandle>& _forbidden_edges, const Eigen::Vector3d& _relative_velocity,
		const vector<OpenMesh::EdgeHandle>& _edges, OpenMesh::EdgeHandle& _best, double& _max_measure) const;

	void SelectVertices_4keys(int _num_contact_edges, vector<int>& _selected_vertices_ids) const;

private:
	OpenPolyMesh* base_mesh_;// may be remeshed before redistribution

	const vector<FaceCluster::ClusterInfo>* original_face_cluster_; // the face cluster info of the base mesh
	const vector<array<int, 2>>* key_contact_pairs_;
	const PartGraph* part_graph_; // the part graph of the base mesh, used to get part centers and velocities

};

