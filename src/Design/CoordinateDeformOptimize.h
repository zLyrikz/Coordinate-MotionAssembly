#pragma once
#include "CoordinateDeformInfo.h"
#include "alglib/src/ap.h"

class CoordinateDeformOptimize
{
public:
	CoordinateDeformOptimize(CoordinateDeformInfo* _info, bool _has_boundary);
	~CoordinateDeformOptimize();

	//the optimization result is stored in info_
	double Optimize();
	//double RepeatedOptimize();

	// use hueristic search method
	double RotationSearch();

public:
	// debug info
	vector<int> key_contact_violation_ids_;

private:
	// this is for alglib optimization, combine objective function and functions of non-linear constraint
	void ObjectiveNConstraintFunction(const alglib::real_1d_array& _x, alglib::real_1d_array& _f, alglib::real_2d_array& _jacobian, void* _ptr);
	void ObjectiveNConstraintFunction_RotationSearch(const alglib::real_1d_array& _x, alglib::real_1d_array& _f, void* _ptr);

	// TODO NEED CHANGE
	//void CheckKeyContactConstraintsViolation(const CoordinateDeformInfo* _info, vector<int>& key_contact_violation_ids) const;

private:
	double ObjectiveFunction(Eigen::VectorXd& _gradient) const;
	double RotationViolationMeasure(bool _debug = false) const;

	int GetNumEqualityConstraints() const
	{
		return info_->GetOffsetDirectionNormNum() +
			info_->GetEdgePerpendicularToOffsetDirectionNum() +
			info_->GetKeyContactNormalPerpendicularToRelativeVelocityNum();
	}
	int GetNumInequalityConstraints() const
	{
		int num_constraints = info_->GetKeyContactSideNum() +
			info_->GetKeyContactRelationNum() +
			/*info_->GetKeyContactDirectionNum() */
			/* + info_->GetAllTetrahedronVolumeNum()*/
			info_->GetNoBlockingNum() /*+ 
			info_->GetKeyContactNormalAngleNum()*/;

		if (!has_boundary_)
		{
			num_constraints += info_->GetOffsetVertexInsideGlobalShapeNum() +
				info_->GetTopVertexOutsideGlobalShapeNum();
		}

		return num_constraints;
	}

	void CheckConstraintsViolation(const CoordinateDeformInfo* _info, bool _debug = false);

private:
	CoordinateDeformInfo* info_;
	bool has_boundary_; // if true, the base mesh has boundary, otherwise it is a closed mesh

	// for debug
public:
	Eigen::VectorXd x_optimal_eigen1_;
	Eigen::VectorXd x_initial_eigen2_;
};

