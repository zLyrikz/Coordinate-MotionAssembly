#pragma once
#include <Eigen/Core>
#include <vector>
#include <array>
using std::vector;
using std::array;

struct ContactPattern
{
	vector<array<int, 2>> key_contact_pairs_;
	vector<int> num_joints_per_pair_;// number of joints for each key contact pair; size = key_contact_pairs_.size(); 
	// key_contact_pairs_[iPair][joint_side_[iPair][iJoint]] is the side that this joint is on.  size = key_contact_pairs_.size(); each inner vector size = num_joints_per_pair_[i].size; 
	// if joint_side == 0, it is on the part of side 0 but it belongs to the part of side 1
	vector<vector<int>> joint_side_;
};

struct ContactSquare
{
	// the square rotates around the relative velocity axis, passing through center
	// the two axis are perpendicular to the relative velocity axis and perpendicular to each other
	// the normal of the square is cos(angle_) * axis_x_ + sin(angle_) * axis_y_; (from part_from to part_to)
	Eigen::Vector3d center_;
	double angle_;

	Eigen::Vector3d axis_x_;
	Eigen::Vector3d axis_y_;

	int part_from_;
	int part_to_;
	Eigen::Vector3d relative_velocity_; // this is the axis of the contact square, from part_from to part_to

	int joint_part_; // which part of the joint belongs to
	double l_up_; // axis_y_ direction is up
	double l_down_;
	double l_forward_; // forward is the direction of relative_velocity_
	double l_back_;	   // back is the opposite direction of relative_velocity_

	void ComputeNormal(Eigen::Vector3d& _normal) const
	{
		_normal = cos(angle_) * axis_x_ + sin(angle_) * axis_y_;
	}

	// tangent is perpendicular to normal and relative_velocity
	void ComputeTangent(Eigen::Vector3d& _tangent) const
	{
		_tangent = -sin(angle_) * axis_x_ + cos(angle_) * axis_y_;
	}

	void GetCorners(vector<Eigen::Vector3d>& _corners) const
	{
		Eigen::Vector3d tangent;
		ComputeTangent(tangent);
		_corners.resize(4);
		_corners[0] = center_ + l_up_ * tangent - l_back_ * relative_velocity_.normalized();
		_corners[1] = center_ + l_up_ * tangent + l_forward_ * relative_velocity_.normalized();
		_corners[2] = center_ - l_down_ * tangent + l_forward_ * relative_velocity_.normalized();
		_corners[3] = center_ - l_down_ * tangent - l_back_ * relative_velocity_.normalized();
	}
};