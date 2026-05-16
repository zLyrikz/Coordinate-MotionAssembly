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

class RedistributeFaces
{
public:
	// Notice that we may remesh the base mesh before redistribution!
	RedistributeFaces(OpenPolyMesh& _base_mesh, const vector<FaceCluster::ClusterInfo>& _original_face_cluster,
		const vector<array<int, 2>>& _key_contact_pairs, const PartGraph& _part_graph,
		const vector<Eigen::Vector3d>& _penrose_normal, const vector<Eigen::Vector3d>& _penrose_tangent);
	~RedistributeFaces() = default;

	// previous method checks normal dot penrose normal, which is not correct
	// this is the refined version
	// make n1*penrose_tangent and n2*penrose_tangent have different signs
	// and make n_a*penrose_normal / n_a*penrose_tangent > n_b*penrose_normal / n_b*penrose_tangent (for when n_a*penrose_tangent > 0 and n_b*penrose_tangent < 0)
	void RedistributeBySwap_1Ring_TwoSides_Refined(vector<FaceCluster::ClusterInfo>& _redistributed, vector<vector<OpenMesh::EdgeHandle>>& _key_edges, 
		/* output */ vector<int>& _constraint1_greater_index,
		RenderElements* _render = nullptr, bool _debug = false);

	// when not the traditional _n_ shape topology, but the L L shape topology, we always make it on the opposite sides
	// this is to avoid disconnected regions after redistribution
	void RedistributeBySwap_1Ring_TwoSides(vector<FaceCluster::ClusterInfo>& _redistributed, vector<vector<OpenMesh::EdgeHandle>>& _key_edges,
		RenderElements* _render = nullptr, bool _debug = false);
	void RedistributeBySwap_1Ring(vector<FaceCluster::ClusterInfo>& _redistributed, vector<vector<OpenMesh::EdgeHandle>>& _key_edges,
		RenderElements* _render = nullptr, bool _debug = false);
	void RedistributeBySwap_1Ring_Old(vector<FaceCluster::ClusterInfo>& _redistributed, vector<vector<OpenMesh::EdgeHandle>>& _key_edges,
		RenderElements* _render = nullptr, bool _debug = false);

	// was trying to redistribute on both sides
	// !!!!!!!!!!!!!!!!! need to address!!!!!!!!!!!!!!
	// NOTICE that the key contact edges may intersect at one vertex, causing the failure of rotation the two edges to relative velocity direction
	void Redistribute_1Ring(vector<FaceCluster::ClusterInfo>& _redistributed, vector<vector<OpenMesh::EdgeHandle>>& _key_edges, 
		RenderElements* _render = nullptr, bool _debug = false);
	void Redistribute_1Ring_Old(RenderElements* _render = nullptr, bool _debug = false);// NOT FINISHED!!!!!!!!!!!

	// how parallel is edge and relative_velocity
	// use abs(cos theta)
	// the larger the better
	double EdgeMeasure(const Eigen::Vector3d& _edge_point1, const Eigen::Vector3d& _edge_point2, 
		const Eigen::Vector3d& _relative_velocity) const;

private:
	void FindBestEdge(const unordered_set<OpenMesh::EdgeHandle>& _forbidden_edges, const Eigen::Vector3d& _relative_velocity,
		const vector<OpenMesh::EdgeHandle>& _edges, OpenMesh::EdgeHandle& _best, double& _max_measure) const;

	void SelectVertices(int _num_contact_edges, vector<int>& _selecte_vertices_ids) const;

private:
	OpenPolyMesh* base_mesh_;// may be remeshed before redistribution
	vector<Eigen::Vector3d> penrose_normal_;// allowed normal direction of key_contact_pairs_; direction must point from part0 to part1
	vector<Eigen::Vector3d> penrose_tangent_;// key_relative_velocity.cross(penrose_normal) (relative velocity of the contact pair should pointing from part0 to part1)

	const vector<FaceCluster::ClusterInfo>* original_face_cluster_; // the face cluster info of the base mesh
	const vector<array<int, 2>>* key_contact_pairs_;
	const PartGraph* part_graph_; // the part graph of the base mesh, used to get part centers and velocities
};

