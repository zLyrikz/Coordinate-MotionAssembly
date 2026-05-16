#pragma once
#include "DesignParameters.h"
#include "Modeling/PartGraph.h"

class AbstractSearchInfo
{
public:
	// the intended unique velocity is stored in part graph, and we will compute the target packed velocity
	AbstractSearchInfo(const vector<vector<array<ContactSquare, 2>>>* _initial_contact, const PartGraph* _part_graph,
		double _lp_tolerance, double _tolerance_t, double _rank_tolerance, double _tolerance_equal);

	// the parameter is only angles for now
	void UpdateContact(const Eigen::VectorXd& _x);

	double UniqueSolutionMeasure() const;


	void GetInitialX(Eigen::VectorXd& _x) const;
	const Eigen::VectorXd* GetTargetPackedVelocity() const { return &target_packed_velocity_; }
	int GetParameterNum() const { return parameter_num_; }
	double GetToleranceT() const { return tolerance_t_; }
	double GetLpTolerance() const { return lp_tolerance_; }
	double GetRankTolerance() const { return rank_tolerance_; }
	double GetToleranceEqual() const { return tolerance_equal_; }
	const vector<vector<array<ContactSquare, 2>>>* GetContact() const { return &contact_; }
private:
	const vector<vector<array<ContactSquare, 2>>>* initial_contact_;
	const PartGraph* part_graph_;
	int parameter_num_;

	vector<vector<array<ContactSquare, 2>>> contact_;
	double lp_tolerance_;
	double tolerance_t_;
	double rank_tolerance_;
	double tolerance_equal_;
	Eigen::VectorXd target_packed_velocity_;// involve only dynamic nodes in the contact graph

};

