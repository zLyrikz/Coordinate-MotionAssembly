#pragma once
#include "Modeling/PartGraph.h"
#include <vector>
#include <array>
#include <random>

#include <Eigen/Core>
using std::vector;
using std::array;
using std::pair;
using Eigen::Vector3d;

// an special way of determing the contact among the parts
// named PenroseContact: since the contact feels like Penrose stair: https://en.wikipedia.org/wiki/Penrose_stairs

class PenroseContact
{
public:
	struct LocalPenroseContact
	{
		// new part is connected to the two old parts
		// form a triangle
		int part_id_;// new part

		int old_part_id1_;
		int old_part_id2_; // the two parts that are in contact

		Vector3d plane_normal_; // the plane of the triangle formed by the two old parts and the new part
	};

public:
	PenroseContact(const PartGraph& _part_graph);
	~PenroseContact();

	// Given part graph
	// find a initial triangle circle in the part graph (randomly)
	// gradually add local contacts to the initial triangle
	bool RepeatedRandomSearch();
	int RandomSearch();
	bool OldRandomSearch();
	void GetInitialTriangle(array<int, 3>& _initial_triangle) const
	{
		_initial_triangle = initial_triangle_;
	}
	void GetLocalContacts(vector<LocalPenroseContact>& _local_contacts) const
	{
		_local_contacts = local_contacts_;
	}


private:
	// input
	const PartGraph* part_graph_; // the part graph, which contains all parts and their contacts

	// each local contact is a triangle formed by the new part and the two old parts
	// all the new parts in local contacts, along with triangle, includes all parts in the part graph
	// note that triangle parts not in any new parts of local contacts
	array<int, 3> initial_triangle_;
	vector<LocalPenroseContact> local_contacts_; 

	std::random_device rd_;
	std::mt19937 g_;
};

