#include "RankContacts.h"
#include <Eigen/Core>
#include <algorithm>
using std::pair;
using std::make_pair;
using std::cout;
using std::endl;
RankContacts::RankContacts(const vector<ContactModel>& _original) : original_contacts_(_original)
{
}

void RankContacts::Rank(vector<int>& _ranked_contacts)
{
	int num_contacts = original_contacts_.size();
	if (num_contacts == 0)
	{
		return;
	}

	vector<double> contact_scores;
	contact_scores.resize(num_contacts);
	for (int iContact = 0; iContact < num_contacts; ++iContact)
	{
		contact_scores[iContact] = EvaluateContactQuality(original_contacts_[iContact]);
	}
	// sort contacts based on scores
	// the larger the score the better the contact
	vector<pair<double, int>> score_index_pairs;
	for (int iContact = 0; iContact < num_contacts; ++iContact)
	{
		score_index_pairs.push_back(make_pair(contact_scores[iContact], iContact));
	}
	// this sorts in descending order
	std::sort(score_index_pairs.begin(), score_index_pairs.end(),
		[](const pair<double, int>& a, const pair<double, int>& b)
		{
			return a.first > b.first;
		});
	_ranked_contacts.clear();
	for (int iContact = 0; iContact < num_contacts; ++iContact)
	{
		_ranked_contacts.push_back(score_index_pairs[iContact].second);
	}

	////print the scores
	//for (int iContact = 0; iContact < num_contacts; ++iContact)
	//{
	//	int contact_id = _ranked_contacts[iContact];
	//	printf("Contact %d: score = %f\n", contact_id, contact_scores[contact_id]);
	//}


	// cout the best contact score, and the weight used and the individual scores
	cout << "Best contact score: " << score_index_pairs[0].first << endl;
	cout << "Weights used: weight_variance = " << weight_variance_ << ", weight_max_angle = " << weight_max_angle_ << ", weight_min_distance = " << weight_min_distance_ << endl;
}

double RankContacts::EvaluateContactQuality(const ContactModel& _contact) const
{
	// outputs a score for the contact quality
	// the higher the score the better the contact

	const vector<ContactModel::ContactPolyline>* polylines = _contact.GetContactPolylines();

	// =================================================
	// 1. is center distributed evenly along the contact polylines
	// 2. is min distance not too small
	// =================================================

	double min_distance = 1e10;
	double sum_variance = 0.0;
	for (int iPolyline = 0; iPolyline < polylines->size(); ++iPolyline)
	{
		const ContactModel::ContactPolyline& polyline = polylines->at(iPolyline);
		const Eigen::Vector3d& start_point = *(polyline.start_position_);
		const Eigen::Vector3d& end_point = *(polyline.end_position_);
		vector<Eigen::Vector3d> key_center_points;
		const vector<ContactModel::KeyContact>& key_contacts = polyline.key_contacts_;
		int num_key = key_contacts.size();
		for (int iKey = 0; iKey < num_key; ++iKey)
		{
			key_center_points.push_back(key_contacts[iKey].center_);
		}
		
		vector<double> distances;
		double total_length = 0.0;
		Eigen::Vector3d prev_point = start_point;
		for (int iPoint = 0; iPoint < key_center_points.size(); ++iPoint)
		{
			double dist = (key_center_points[iPoint] - prev_point).norm();
			distances.push_back(dist);
			total_length += dist;
			prev_point = key_center_points[iPoint];
		}
		double dist = (end_point - prev_point).norm();
		distances.push_back(dist);
		total_length += dist;

		double average_length = total_length / distances.size();
		double variance = 0.0;
		for (int iDist = 0; iDist < distances.size(); ++iDist)
		{
			variance += (distances[iDist] - average_length) * (distances[iDist] - average_length);
		}
		variance /= distances.size();

		sum_variance += variance;

		// hangle min distance
		for (int iDist = 0; iDist < distances.size(); ++iDist)
		{
			if (distances[iDist] < min_distance)
			{
				min_distance = distances[iDist];
			}
		}
	}

	// =================================================
	// 3. is max angle close to 0.0
	// =================================================
	double max_angle = 0.0;
	for (int iPolyline = 0; iPolyline < polylines->size(); ++iPolyline)
	{
		const ContactModel::ContactPolyline& polyline = polylines->at(iPolyline);
		const vector<ContactModel::KeyContact>& key_contacts = polyline.key_contacts_;
		int num_key = key_contacts.size();
		for (int iKey = 0; iKey < num_key; ++iKey)
		{
			double angle = abs(key_contacts[iKey].angle_);
			if (angle > max_angle)
			{
				max_angle = angle;
			}
		}
	}

	// weighted sum

	double weighted_variance = weight_variance_ * (-sum_variance);
	double weighted_max_angle = weight_max_angle_ * (-max_angle);
	double weighted_min_distance = weight_min_distance_ * min_distance;
	double total_score = weighted_variance + weighted_max_angle + weighted_min_distance;

	//cout << "Contact quality: variance = " << sum_variance << ", max angle = " << max_angle << ", min distance = " << min_distance << endl;
	//cout << "Weighted indiviual qualities: weighted_variance = " << weighted_variance << ", weighted_ max angle = " << weighted_max_angle << ", weighted_min_distance = " << weighted_min_distance << endl;


	return total_score;
}
