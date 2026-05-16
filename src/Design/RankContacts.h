#pragma once
#include "Modeling/ContactModel.h"

class RankContacts
{
public:
	RankContacts(const vector<ContactModel>& _original);

	void SetWeights(double _weight_variance, double _weight_max_angle, double _weight_min_distance)
	{
		weight_variance_ = _weight_variance;
		weight_max_angle_ = _weight_max_angle;
		weight_min_distance_ = _weight_min_distance;
	}
	void Rank(vector<int>& _ranked_contacts);

	double EvaluateContactQuality(const ContactModel& _contact) const;

private:
	const vector<ContactModel>& original_contacts_;

	double weight_variance_ = 0.0;
	double weight_max_angle_ = 1.0;//-1.0; // 
	double weight_min_distance_ = 1.0;//0.0;// 
};

