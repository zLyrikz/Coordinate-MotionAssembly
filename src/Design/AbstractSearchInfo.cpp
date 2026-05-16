#include "AbstractSearchInfo.h"
#include "Disassembly/ContactGraph.h"
#include "Disassembly/UniqueSolutionTest.h"

using std::cout;
using std::endl;
AbstractSearchInfo::AbstractSearchInfo(const vector<vector<array<ContactSquare, 2>>>* _initial_contact, const PartGraph* _part_graph,
	double _lp_tolerance, double _tolerance_t, double _rank_tolerance, double _tolerance_equal)
{
	initial_contact_ = _initial_contact;
	part_graph_ = _part_graph;
	contact_ = *initial_contact_;
	lp_tolerance_ = _lp_tolerance;
	tolerance_t_ = _tolerance_t;
	rank_tolerance_ = _rank_tolerance;
	tolerance_equal_ = _tolerance_equal;

	parameter_num_ = 0;
	for (int iPair = 0; iPair < contact_.size(); ++iPair)
	{
		for (int iJoint = 0; iJoint < contact_[iPair].size(); ++iJoint)
		{
			parameter_num_ += 2; // two angles for each joint
		}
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
			cout << "!!!!!!!!!!ERROR!!!!!!!!!!!!!!! AbstractSearchInfo::AbstractSearchInfo: error, fixed part is dynamic" << endl;
			assert(false);
		}
	}

}

void AbstractSearchInfo::UpdateContact(const Eigen::VectorXd& _x)
{
	int count_index = 0;
	for (int iPair = 0; iPair < contact_.size(); ++iPair)
	{
		for (int iJoint = 0; iJoint < contact_[iPair].size(); ++iJoint)
		{
			for (int iSquare = 0; iSquare < 2; ++iSquare)
			{
				contact_[iPair][iJoint][iSquare].angle_ = _x(count_index);
				count_index++;
			}
		}
	}
}

double AbstractSearchInfo::UniqueSolutionMeasure() const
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

void AbstractSearchInfo::GetInitialX(Eigen::VectorXd& _x) const
{
	_x.setZero(parameter_num_);
	int count_index = 0;
	for (int iPair = 0; iPair < initial_contact_->size(); ++iPair)
	{
		for (int iJoint = 0; iJoint < (*initial_contact_)[iPair].size(); ++iJoint)
		{
			for (int iSquare = 0; iSquare < 2; ++iSquare)
			{
				_x(count_index) = (*initial_contact_)[iPair][iJoint][iSquare].angle_;
				count_index++;
			}
		}
	}
}