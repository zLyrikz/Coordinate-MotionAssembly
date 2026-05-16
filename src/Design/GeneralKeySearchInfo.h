#pragma once
#include "Modeling/PartGraph.h"
#include "Modeling/ContactModel.h"
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
typedef CGAL::Exact_predicates_inexact_constructions_kernel K2;
//typedef CGAL::Exact_predicates_exact_constructions_kernel K;
//typedef Kernel::Point_3 Point;
//typedef Kernel::Vector_3 Vector;
typedef CGAL::Surface_mesh<K2::Point_3> SurfaceMeshExact;

// the parameter is NOT ONLY angles for each key contact, but ALSO other continuous variables, that's why "General" is used here
class GeneralKeySearchInfo
{
public:
	GeneralKeySearchInfo(const ContactModel* _initial_contact_model, const PartGraph* _part_graph,
		double _lp_tolerance, double _tolerance_t, double _rank_tolerance, double _tolerance_equal);

	// the parameter is 
	// Junction Point:
	//		u, v, w: 3 parameters for each junction point
	// KeyContact:
	// center position 
	//		slides on the contact polyline: t
	//		move up and down along the axis_y_: offset_up_down
	// contact square 
	//		sizes: l_forward, l_back
	// 	    orientation: angles
	// total: 1 + 1 + 2 + 1 = 5 parameters for each KeyContact
	// KeyContact parameter order: for each key contact pair, for each key contact, t, offset_up_down, l_forward, l_back, angle
	// total parameter num = 3 * junction point num + sum of key contact num * 5 
	void UpdateContact(const Eigen::VectorXd& _x);
	void FullUpdateContact(const Eigen::VectorXd& _x);

	// order: junction point u, v, w; key contact t, offset_up_down, l_forward, l_back, angle
	void SetBoxConstraints(const array<array<double, 2>, 8>& _box_constraints);
	void SetRegionCannotTouched(const SurfaceMeshExact& _region);
	bool IsRegionCannotTouchedSet() const { return is_region_cannot_touch_set_; }

	double UniqueSolutionMeasure() const;

	// TODO increase the gap for center order constraint
	// output _constraint_values is the function values for each center order constraint
	bool IsCenterOrderConstraintBuiltIn() const { return center_order_built_in_; }
	void CenterOrderConstraints(vector<double>& _constraint_values) const;
	const vector<array<double, 2>>* GetCenterOrderConstraintsBound() const { return &center_order_constraints_bound_; }
	void RegionCannotTouchedConstraints(double& _constraint_value);
	const array<double, 2>* GetRegionCannotTouchedConstraintsBound() const { return &cannot_touched_constraints_bound_; }

	void GetInitialX(Eigen::VectorXd& _x) const;

	const Eigen::VectorXd* GetTargetPackedVelocity() const { return &target_packed_velocity_; }
	int GetParameterNum() const { return parameter_num_; }
	const array<array<double, 2>, 8>* GetBoxConstraints() const { return &box_constraints_; }
	void GetBoxConstraints_Upper(vector<double>& _upper);// size of upper will be parameter number
	void GetBoxConstraints_Lower(vector<double>& _lower);// size of _lower will be parameter number
	double GetToleranceT() const { return tolerance_t_; }
	double GetLpTolerance() const { return lp_tolerance_; }
	double GetRankTolerance() const { return rank_tolerance_; }
	double GetToleranceEqual() const { return tolerance_equal_; }
	const ContactModel* GetContact() const { return &contact_; }
	const PartGraph* GetPartGraph() const { return part_graph_; }
private:
	const ContactModel* initial_contact_;
	const PartGraph* part_graph_;
	int key_contact_pair_num_;
	vector<int> each_pair_contact_num_;//size = key_contact_pair_num_
	int junction_num_;
	int parameter_num_;
	array<array<double, 2>, 8> box_constraints_;// for each type of parameter, its lower and upper bound
	bool center_order_built_in_;// if true, different update method given x, so no need to set center order constraints
	vector<vector<double>> center_minimal_gap_;// for each key contact pair, for each key contact gap, its center minimal gap value for t values, used in center order constraint
	vector<array<double, 2>> center_order_constraints_bound_;// center order constraint values' (lower, upper) bounds; index corresponds to the _constraint_values in CenterOrderConstraint function
	bool is_region_cannot_touch_set_;
	SurfaceMeshExact region_cannot_touched_;// a penalty region that the contact square center cannot touch
	array<double, 2> cannot_touched_constraints_bound_;// constraint values' (lower, upper) bounds; index corresponds to the _constraint_values in XXXConstraint function

	ContactModel contact_;
	double lp_tolerance_;
	double tolerance_t_;
	double rank_tolerance_;
	double tolerance_equal_;
	Eigen::VectorXd target_packed_velocity_;// involve only dynamic nodes in the contact graph

};

