#pragma once
#include "RotationSearchInfo.h"
#include "alglib/src/ap.h"



class RotationSearch
{
public:
	RotationSearch(RotationSearchInfo* _info, bool _has_boundary);
	~RotationSearch();

	//the optimization result is stored in info_
	double Optimize();
	//double OptimizeTest();

private:
	void ObjectiveNConstraintFunction(const alglib::real_1d_array& _x, alglib::real_1d_array& _f, void* _ptr);

private:
	double ObjectiveFunction(int _debug = 0) const;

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

	// copy from CoordinateDeformOptimize CheckConstraintsViolation
	void CheckConstraintsViolation(const RotationSearchInfo* _info, bool _debug = false);
private:
	RotationSearchInfo* info_;
	bool has_boundary_; // if true, the base mesh has boundary, otherwise it is a closed mesh


public:
	//// debug variables
	Eigen::VectorXd x_Optimize_;
	//Eigen::VectorXd x_OptimizeTest_;

};

