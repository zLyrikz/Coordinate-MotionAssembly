#include "KeySearchInfo.h"
#include "Disassembly/ContactGraph.h"
#include "Disassembly/UniqueSolutionTest.h"
using std::cout;
using std::endl;
KeySearchInfo::KeySearchInfo(const ContactModel* _initial_contact_model, const PartGraph* _part_graph, double _lp_tolerance, double _tolerance_t, double _rank_tolerance, double _tolerance_equal)
{
	initial_contact_ = _initial_contact_model;
	part_graph_ = _part_graph;
	contact_ = *_initial_contact_model;
	lp_tolerance_ = _lp_tolerance;
	tolerance_t_ = _tolerance_t;
	rank_tolerance_ = _rank_tolerance;
	tolerance_equal_ = _tolerance_equal;

	vector<vector<const ContactModel::KeyContact*>> key_contacts = initial_contact_->GetKeyContacts();
	key_contact_pair_num_ = key_contacts.size();
	each_pair_contact_num_.resize(key_contact_pair_num_);
	for (int iPair = 0; iPair < key_contacts.size(); ++iPair)
	{
		each_pair_contact_num_[iPair] = key_contacts[iPair].size();
	}
	parameter_num_ = 0;
	for (int iPair = 0; iPair < key_contact_pair_num_; ++iPair)
	{
		parameter_num_ += each_pair_contact_num_[iPair];

	}

	// -----------------------------------------------------------------------------
	// compute the target packed velocity (the unique solution)
	// -----------------------------------------------------------------------------
	// construct the contact graph
	shared_ptr<ContactGraph<double>> contact_graph;
	contact_graph = make_shared<ContactGraph<double>>();
	vector<bool> atboundary;
	atboundary.assign(part_graph_->GetPartNum(), false);
	int fixed_part_id = 0; // set the first part as fixed part
	atboundary[fixed_part_id] = true;
	contact_graph->buildAbstractGraph(part_graph_->GetPartNum(), *initial_contact_, atboundary);

	const std::vector<Eigen::Vector3d>& part_velocity = *part_graph_->GetPartVelocityPointer();
	target_packed_velocity_.setZero(contact_graph->dynamic_nodes.size() * 6);
	for (weak_ptr<ContactGraphNode<double>> DynamicNode : contact_graph->dynamic_nodes)
	{
		target_packed_velocity_[DynamicNode.lock()->dynamicID * 6] = part_velocity[DynamicNode.lock()->staticID][0] - part_velocity[fixed_part_id][0];
		target_packed_velocity_[DynamicNode.lock()->dynamicID * 6 + 1] = part_velocity[DynamicNode.lock()->staticID][1] - part_velocity[fixed_part_id][1];
		target_packed_velocity_[DynamicNode.lock()->dynamicID * 6 + 2] = part_velocity[DynamicNode.lock()->staticID][2] - part_velocity[fixed_part_id][2];
		target_packed_velocity_[DynamicNode.lock()->dynamicID * 6 + 3] = 0.0;
		target_packed_velocity_[DynamicNode.lock()->dynamicID * 6 + 4] = 0.0;
		target_packed_velocity_[DynamicNode.lock()->dynamicID * 6 + 5] = 0.0;

		if (DynamicNode.lock()->staticID == fixed_part_id)
		{
			cout << "!!!!!!!!!!ERROR!!!!!!!!!!!!!!! KeySearchInfo::KeySearchInfo: error, fixed part is dynamic" << endl;
			assert(false);
		}
	}

}

void KeySearchInfo::UpdateContact(const Eigen::VectorXd& _x)
{
	int count_index = 0;
	for (int iPair = 0; iPair < key_contact_pair_num_; ++iPair)
	{
		for (int iContact = 0; iContact < each_pair_contact_num_[iPair]; ++iContact)
		{
			contact_.UpdateKeyContactAngles(iPair, iContact, _x[count_index]);
			count_index++;
		}
	}
}
void KeySearchInfo::FullUpdateContact(const Eigen::VectorXd& _x)
{
	UpdateContact(_x);
	contact_.UpdateContactPolylines_DefaultOffsetDirection();
}
/*************************************************************************
This function sets seed used by internal RNG.

By default, a random seed is used, i.e. every time you run the solver,  we
seed its generator with a new value obtained  from  the  system-wide  RNG.
Thus, the solver returns non-deterministic results. You  can  change  such
a behavior by specifying a fixed positive seed value.

INPUT PARAMETERS:
	S           -   optimizer structure
	SeedVal     -   seed value:
					* positive values are used for  seeding  RNG  with  a
					  fixed  seed,  i.e.  subsequent  runs  on  the  same
					  objective will return the same results
					* non-positive seed means that a random  seed is used
					  for every run, i.e. subsequent  runs  on  the  same
					  objective will return slightly different results

  -- ALGLIB --
	 Copyright 26.04.2024 by Bochkanov Sergey
*************************************************************************/
//void mindfsetseed(mindfstate& s, const ae_int_t seedval, const xparams _xparams = alglib::xdefault);


double KeySearchInfo::UniqueSolutionMeasure() const
{
	// construct the contact graph
	shared_ptr<ContactGraph<double>> contact_graph;
	contact_graph = make_shared<ContactGraph<double>>();
	vector<bool> atboundary;
	atboundary.assign(part_graph_->GetPartNum(), false);
	atboundary[0] = true;
	contact_graph->buildAbstractGraph(part_graph_->GetPartNum(), contact_, atboundary);

	bool is_2D = false;
	bool is_translation_only = false;
	UniqueSolutionTest unique_solution_test(target_packed_velocity_, contact_graph, is_2D, tolerance_equal_, is_translation_only);

	double linear_program_value = 0.0;
	int unique_id = unique_solution_test.LinearProgramValue(lp_tolerance_, tolerance_t_, rank_tolerance_, linear_program_value, nullptr, false);

	return linear_program_value;
}

void KeySearchInfo::GetInitialX(Eigen::VectorXd& _x) const
{
	_x.setZero(parameter_num_);
	vector<vector<const ContactModel::KeyContact*>> key_contacts = initial_contact_->GetKeyContacts();

	int count_index = 0;
	for (int iPair = 0; iPair < key_contact_pair_num_; ++iPair)
	{
		for (int iContact = 0; iContact < each_pair_contact_num_[iPair]; ++iContact)
		{
			_x(count_index) = key_contacts[iPair][iContact]->angle_;
			count_index++;
			
		}
	}
}