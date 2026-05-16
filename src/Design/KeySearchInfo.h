#pragma once
#include "Modeling/ContactModel.h"
#include "Modeling/PartGraph.h"

// the parameter is only angles
class KeySearchInfo
{
public:
	KeySearchInfo(const ContactModel* _initial_contact_model, const PartGraph* _part_graph,
		double _lp_tolerance, double _tolerance_t, double _rank_tolerance, double _tolerance_equal);
	
	void UpdateContact(const Eigen::VectorXd& _x);
	void FullUpdateContact(const Eigen::VectorXd& _x);
	double UniqueSolutionMeasure() const;

	void GetInitialX(Eigen::VectorXd& _x) const;

	const Eigen::VectorXd* GetTargetPackedVelocity() const { return &target_packed_velocity_; }
	int GetParameterNum() const { return parameter_num_; }
	double GetToleranceT() const { return tolerance_t_; }
	double GetLpTolerance() const { return lp_tolerance_; }
	double GetRankTolerance() const { return rank_tolerance_; }
	double GetToleranceEqual() const { return tolerance_equal_; }
	const ContactModel* GetContact() const { return &contact_; }
private:
	const ContactModel* initial_contact_;
	const PartGraph* part_graph_;
	int key_contact_pair_num_;
	vector<int> each_pair_contact_num_;
	int parameter_num_;

	ContactModel contact_;
	double lp_tolerance_;
	double tolerance_t_;
	double rank_tolerance_;
	double tolerance_equal_;
	Eigen::VectorXd target_packed_velocity_;// involve only dynamic nodes in the contact graph
};

