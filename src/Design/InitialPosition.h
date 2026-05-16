#pragma once
#include "DesignParameters.h"
#include "FaceCluster.h"
#include "Modeling/PartGraph.h"
#include "Modeling/ContactModel.h"
#include "Render/RenderElements.h"
#include <vector>
#include <Eigen/Core>
#include <OpenMesh/Core/Mesh/PolyMesh_ArrayKernelT.hh>
#include <array>
#include <unordered_set>
using std::unordered_set;
using std::vector;
using std::array;
typedef OpenMesh::PolyMesh_ArrayKernelT<>  OpenPolyMesh;

// determine the initial parameters of the contacts(joints)
// input face_cluster, pattern
// output initial contact parameters for each key contact pair
class InitialPosition
{
public:
	// use default pattern
	InitialPosition(const OpenPolyMesh& _base_mesh, const vector<FaceCluster::ClusterInfo>& _original_face_cluster,
		const vector<array<int, 2>>& _key_contact_pairs, const PartGraph& _part_graph);
	~InitialPosition() = default;

	// size of _number_key and _key_orientation should be the same as key_contact_pairs_.size()
	void FindInitialContact(const vector<int>& _number_key, const vector<vector<bool>>& _key_orientation, 
		double _offset_distance, double _joint_length, ContactModel& _contact_model, RenderElements* _render = nullptr, bool _debug = false);

private:
	const OpenPolyMesh* base_mesh_;
	const vector<FaceCluster::ClusterInfo>* original_face_cluster_; // the face cluster info of the base mesh
	const PartGraph* part_graph_; // the part graph of the base mesh, used to get part centers and velocities
	const vector<array<int, 2>> key_contact_pairs_;


	// xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
	// previous version
	// xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
public:
	

	void FindInitialContactOld(double _offset_distance, double _joint_length, RenderElements* _render = nullptr, bool _debug = false);

	const vector<vector<array<ContactSquare, 2>>>* GetInitialContact() const { return &initial_contact_; }
	const ContactPattern* GetContactPattern() const { return &pattern_; }
private:
	void InitializeContactSize();// after setting pattern

	void FindPointOnPolyline(const double& _length, const vector<Eigen::Vector3d>& _polyline, const double& _full_length,
		Eigen::Vector3d& _out, int& _segment) const;

	// axis_x is oriented such that it is the normal of the contact square that matches the _joint_side
	// so that the rotating angle can be roughly in [-pi/2, pi/2]
	// axis_y is oriented so that it is roughly in the direction of the base surface normal of the joint_side
	// 
	// v_relative pointing from joint_side 0 to joint_side 1
	// joint_expand_direction is the direction that the joint expands, pointing from joint_side 0 to joint_side 1
	// side0_vertex_normal and side1_vertex_normal are the base surface normals, at the center vertices on the two sides of the joint
	void DetermineContactOrientation(int _joint_side, const Eigen::Vector3d& _v_relative, const Eigen::Vector3d& _joint_expand_direction, 
		const Eigen::Vector3d& _side0_vertex_normal, const Eigen::Vector3d& _side1_vertex_normal,
		array<ContactSquare, 2>& _joint) const;

	// previous version
	ContactPattern pattern_;
	vector<vector<array<ContactSquare, 2>>> initial_contact_;// outer vector is key contact pairs, inner vector is joints of the contact pair, array is two sides of the joint
};

