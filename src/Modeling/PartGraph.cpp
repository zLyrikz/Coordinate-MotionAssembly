#include "PartGraph.h"
#include "PartGraph.h"
#include <Eigen/Geometry>
#include <fstream>
#include <iostream>
using std::cout;
using std::endl;

PartGraph::PartGraph()
{
	part_num_ = 0;
}

PartGraph::~PartGraph()
{
}

void PartGraph::Initialize(int _part_num)
{
	Clear();
	part_num_ = _part_num;
	part_center_.resize(part_num_, Eigen::Vector3d::Zero());
	part_velocity_.resize(part_num_, Eigen::Vector3d(1.0, 0.0, 0.0));
}

void PartGraph::AddOnePart()
{
	part_num_++;
	part_center_.push_back(Eigen::Vector3d::Zero());
	part_velocity_.push_back(Eigen::Vector3d(1.0, 0.0, 0.0));
}


void PartGraph::AddOrRemoveEdge(int _part_id1, int _part_id2)
{
	//if (_part_id1 == _part_id2 || _part_id1 >= part_num_ || _part_id2 >= part_num_ || _part_id1 < 0 || _part_id2 < 0)
	//{
	//	return;
	//}

	//int smaller_id = _part_id1 < _part_id2 ? _part_id1 : _part_id2;
	//int larger_id = _part_id1 < _part_id2 ? _part_id2 : _part_id1;

	//Eigen::Vector2i edge(smaller_id, larger_id);// keep first part id < second part id
	//if (contact_edge_.size() == 0)
	//{
	//	contact_edge_.push_back(edge);
	//}
	//else
	//{
	//	bool is_exist = false;
	//	for (int i = 0; i < contact_edge_.size(); i++)
	//	{
	//		if ((contact_edge_[i](0) == edge(0) && contact_edge_[i](1) == edge(1)) || 
	//			(contact_edge_[i](0) == edge(1) && contact_edge_[i](1) == edge(0)))
	//		{
	//			contact_edge_.erase(contact_edge_.begin() + i);
	//			is_exist = true;
	//			break;
	//		}
	//	}
	//	if (!is_exist)
	//	{
	//		contact_edge_.push_back(edge);
	//	}
	//}

	int exist_id = AddEdge(_part_id1, _part_id2);
	if (exist_id != -1)
	{
		contact_edge_.erase(contact_edge_.begin() + exist_id);
	}
}

int PartGraph::AddEdge(int _part_id1, int _part_id2)
{
	if (_part_id1 == _part_id2 || _part_id1 >= part_num_ || _part_id2 >= part_num_ || _part_id1 < 0 || _part_id2 < 0)
	{
		return -1;
	}
	int smaller_id = _part_id1 < _part_id2 ? _part_id1 : _part_id2;
	int larger_id = _part_id1 < _part_id2 ? _part_id2 : _part_id1;
	Eigen::Vector2i edge(smaller_id, larger_id);// keep first part id < second part id
	int exist_id = -1;
	for (int i = 0; i < contact_edge_.size(); i++)
	{
		if ((contact_edge_[i](0) == edge(0) && contact_edge_[i](1) == edge(1)) ||
			(contact_edge_[i](0) == edge(1) && contact_edge_[i](1) == edge(0)))
		{
			exist_id = i;
			break;
		}
	}
	if (exist_id == -1)
	{
		contact_edge_.push_back(edge);
		cout << "add edge " << edge(0) << " " << edge(1) << endl;
	}
	
	return exist_id;
}

void PartGraph::AddOrRemoveFace(const std::vector<int>& _face_ids, bool _remove)
{
	if (_face_ids.size() < 3)
	{
		return;
	}
	if (face_ids_.size() == 0)
	{
		face_ids_.push_back(_face_ids);
	}
	else
	{
		bool is_exist = false;
		for (int i = 0; i < face_ids_.size(); i++)
		{
			if (face_ids_[i].size() == _face_ids.size())
			{
				bool is_same = false;
				// test if the face is the same 
				// comparing if all vertices are the same, 
				// note we need to loop the face_ids_[i], set each element as possible start point, if any of a start point results in the same vertices id, then the face is the same
				for (int j = 0; j < _face_ids.size(); j++)
				{
					bool is_same_this_time = true;
					for (int k = 0; k < _face_ids.size(); k++)
					{
						if (face_ids_[i][k] != _face_ids[(j + k) % _face_ids.size()])
						{
							is_same_this_time = false;
							break;
						}
					}
					if (is_same_this_time)
					{
						is_same = true;
						break;
					}
				}
				
				if (is_same)
				{
					if (_remove)
					{
						face_ids_.erase(face_ids_.begin() + i);
					}
					is_exist = true;
					break;
				}
			}
		}
		if (!is_exist)
		{
			face_ids_.push_back(_face_ids);
		}
	}

	// update contact edges
	UpdateContactEdges();
}

void PartGraph::MovePartCenter(int _part_id, const Eigen::Vector3d& _translation)
{
	if (_part_id >= part_num_ || _part_id < 0)
	{
		return;
	}
	part_center_[_part_id] += _translation;
}

void PartGraph::RotatePartVelocity(int _part_id, int _axis, double _angle)
{
	if (_part_id >= part_num_ || _part_id < 0)
	{
		return;
	}
	Eigen::Matrix3d rotation = Eigen::AngleAxisd(_angle, Eigen::Vector3d::Unit(_axis)).toRotationMatrix();
	part_velocity_[_part_id] = rotation * part_velocity_[_part_id];
}

void PartGraph::Clear()
{
	part_num_ = 0;
	part_center_.clear();
	part_velocity_.clear();
	contact_edge_.clear();
	relative_velocity21_.clear();
	part_relative_velocity_.clear();
	fixed_parts_.clear();
	part_relative_velocity_.clear();
}

void PartGraph::ReadPartGraph(const std::string& _file)
{
	Clear();
	// read from a .txt file
	std::ifstream file(_file);
	if (!file.is_open())
	{
		std::cout << "ERROR PartGraph::ReadPartGraph: Cannot open file " << _file << std::endl;
		return;
	}

	std::string line;
	file >> line >> part_num_;

	part_center_.resize(part_num_);
	part_velocity_.resize(part_num_);

	file >> line; // Read "part_center"
	for (int i = 0; i < part_num_; i++)
	{
		file >> part_center_[i][0] >> part_center_[i][1] >> part_center_[i][2];
	}

	file >> line; // Read "part_velocity"
	for (int i = 0; i < part_num_; i++)
	{
		file >> part_velocity_[i][0] >> part_velocity_[i][1] >> part_velocity_[i][2];
	}

	//int contact_edge_size;
	//file >> line >> contact_edge_size; // Read "contact_edge" and its size
	//contact_edge_.resize(contact_edge_size);
	//for (int i = 0; i < contact_edge_size; i++)
	//{
	//	file >> contact_edge_[i][0] >> contact_edge_[i][1];
	//}

	// read face ids
	int face_size;
	file >> line >> face_size;
	face_ids_.resize(face_size);
	for (int i = 0; i < face_size; i++)
	{
		int face_id_size;
		file >> face_id_size;
		face_ids_[i].resize(face_id_size);
		for (int j = 0; j < face_id_size; j++)
		{
			file >> face_ids_[i][j];
		}
	}

	file.close();

	// update contact edges
	UpdateContactEdges();
}

void PartGraph::ComputeRelativeVelocity()
{
	relative_velocity21_.resize(contact_edge_.size(), Eigen::Vector3d::Zero());
	for (int i = 0; i < contact_edge_.size(); i++)
	{
		relative_velocity21_[i] = part_velocity_[contact_edge_[i](1)] - part_velocity_[contact_edge_[i](0)];
	}
}

void PartGraph::ComputeRelativeVelocityToFixedParts(const std::vector<int>& _fixed_parts)
{
	fixed_parts_ = _fixed_parts;
	part_relative_velocity_.resize(part_num_, std::vector<Eigen::Vector3d>(fixed_parts_.size(), Eigen::Vector3d::Zero()));
	for (int i = 0; i < part_num_; i++)
	{
		for (int j = 0; j < fixed_parts_.size(); j++)
		{
			part_relative_velocity_[i][j] = part_velocity_[i] - part_velocity_[fixed_parts_[j]];
		}
	}
}

const std::vector<Eigen::Vector3d>* PartGraph::GetRelativeVelocity() const
{
	return &relative_velocity21_;
}

bool PartGraph::GetRelativeVelocityToFixedParts(Eigen::MatrixXd& _part_centers, Eigen::MatrixXd& _end_points) const
{
	if (part_relative_velocity_.size() != part_num_)
	{
		return false;
	}
	assert(part_relative_velocity_[0].size() == fixed_parts_.size());
	int row_num = part_num_ * fixed_parts_.size();
	_part_centers.resize(row_num, 3);
	_end_points.resize(row_num, 3);
	for (int iPart = 0; iPart < part_num_; ++iPart)
	{
		for (int iFixed = 0; iFixed < fixed_parts_.size(); ++iFixed)
		{
			_part_centers.row(iPart * fixed_parts_.size() + iFixed) = part_center_[iPart].transpose();
			_end_points.row(iPart * fixed_parts_.size() + iFixed) = part_center_[iPart].transpose() + part_relative_velocity_[iPart][iFixed].transpose();
		}
	}
	return true;
}

void PartGraph::RotatePartCenter(int _part_id, Eigen::Vector3d rotCenter, Eigen::Vector3d rotAxis, double rotAngle)
{
	if (_part_id >= part_num_ || _part_id < 0)
	{
		return;
	}
	Eigen::Matrix3d rotation = Eigen::AngleAxisd(rotAngle, rotAxis).toRotationMatrix();
	part_center_[_part_id] = rotation * (part_center_[_part_id] - rotCenter) + rotCenter;
}

void PartGraph::ScalePartVelocity(int _part_id, double _facetor)
{
	if (_part_id >= part_num_ || _part_id < 0)
	{
		return;
	}
	part_velocity_[_part_id] += _facetor * part_velocity_[_part_id].normalized();
}

int PartGraph::GetPartNum() const
{
	return part_num_;
}

Eigen::MatrixXd PartGraph::GetPartCenter() const
{
	Eigen::MatrixXd part_center(part_num_, 3);
	for (int i = 0; i < part_num_; i++)
	{
		part_center.row(i) = part_center_[i].transpose();
	}
	return part_center;
}

Eigen::MatrixXd PartGraph::GetPartVelocity() const
{
	Eigen::MatrixXd part_velocity(part_num_, 3);
	for (int i = 0; i < part_num_; i++)
	{
		part_velocity.row(i) = part_velocity_[i].transpose();
	}
	return part_velocity;
}

Eigen::MatrixXi PartGraph::GetContactEdges() const
{
	Eigen::MatrixXi contact_edges(contact_edge_.size(), 2);
	for (int i = 0; i < contact_edge_.size(); i++)
	{
		contact_edges.row(i) = contact_edge_[i].transpose();
	}
	return contact_edges;
}

const std::vector<Eigen::Vector3d>* PartGraph::GetPartVelocityPointer() const
{
	return &part_velocity_;
}

const std::vector<Eigen::Vector2i>* PartGraph::GetContactEdgesPointer() const
{
	return &contact_edge_;
}

void PartGraph::GetPartEdgePoints(Eigen::MatrixXd& _starting_points, Eigen::MatrixXd& _end_points) const
{
	_starting_points.resize(contact_edge_.size(), 3);
	_end_points.resize(contact_edge_.size(), 3);
	for (int i = 0; i < contact_edge_.size(); i++)
	{
		_starting_points.row(i) = part_center_[contact_edge_[i](0)].transpose();
		_end_points.row(i) = part_center_[contact_edge_[i](1)].transpose();
	}
}

void PartGraph::GetRelativeVelocity(int _part_from, int _part_to, Eigen::Vector3d& _relative_velocity) const
{
	_relative_velocity = part_velocity_[_part_to] - part_velocity_[_part_from];
}

void PartGraph::SavePartGraph(const std::string& _file) const
{
	// save to a .txt file
	std::ofstream file(_file);
	if (!file.is_open())
	{
		std::cout << "ERROR: PartGraph::SavePartGraph Cannot open file " << _file << std::endl;
		return;
	}

	file << "part_number " << part_num_ << std::endl;
	file << "part_center" << std::endl;
	for (int i = 0; i < part_num_; i++)
	{
		file << part_center_[i](0) << " " << part_center_[i](1) << " " << part_center_[i](2) << std::endl;
	}
	file << "part_velocity" << std::endl;
	for (int i = 0; i < part_num_; i++)
	{
		file << part_velocity_[i](0) << " " << part_velocity_[i](1) << " " << part_velocity_[i](2) << std::endl;
	}

	//file << "contact_edge " << contact_edge_.size() << std::endl;
	//for (int i = 0; i < contact_edge_.size(); i++)
	//{
	//	file << contact_edge_[i](0) << " " << contact_edge_[i](1) << std::endl;
	//}

	// save face ids
	file << "face_ids " << face_ids_.size() << std::endl;
	for (int i = 0; i < face_ids_.size(); i++)
	{
		file << face_ids_[i].size() << " ";
		for (int j = 0; j < face_ids_[i].size(); j++)
		{
			file << face_ids_[i][j] << " ";
		}
		file << std::endl;
	}

	file.close();
}

void PartGraph::IsRespectRelativeVelocity(const VelocityData& _solution) const
{
	int same_num = 0;
	int parallel_count = 0;
	int different_num = 0;
	for (int iEdge = 0; iEdge < relative_velocity21_.size(); iEdge++)
	{
		int part1 = contact_edge_[iEdge](0);
		int part2 = contact_edge_[iEdge](1);
		Eigen::Vector3d relative_velocity = relative_velocity21_[iEdge];
		Eigen::Vector3d relative_velocity_solution = _solution.traslation[part2] - _solution.traslation[part1];



		if ((relative_velocity_solution - relative_velocity21_[iEdge]).norm() < 1e-5)
		{
			same_num++;
			parallel_count++;
		}
		else if (relative_velocity_solution.norm() < 1e-5)
		{
			same_num++;// count it as same
			parallel_count++;
		}
		else if (relative_velocity_solution.cross(relative_velocity21_[iEdge]).norm() < 1e-5)// check parallel
		{
			if (relative_velocity_solution.dot(relative_velocity21_[iEdge]) > 0)
			{
				parallel_count++;
			}
		}
		else
		{
			different_num++;
		}

	}

	if (different_num > 0)
	{
		std::cout << "ERROR: PartGraph::IsRespectRelativeVelocity: total contact pairs " << relative_velocity21_.size() << ", among which " << different_num << " relative velocities are different!" << std::endl;
	}
	else if (same_num == relative_velocity21_.size())
	{
		std::cout << "PartGraph::IsRespectRelativeVelocity: All relative velocities are same!" << std::endl;
	}
	else if (parallel_count == relative_velocity21_.size())
	{
		std::cout << "PartGraph::IsRespectRelativeVelocity: All relative velocities are parallel!" << std::endl;
	}
	else
	{
		std::cout << "ERROR PartGraph::IsRespectRelativeVelocity:  should not have such case" << std::endl;
	}



}

void PartGraph::UpdateContactEdges()
{
	contact_edge_.clear();
	for (int i = 0; i < face_ids_.size(); i++)
	{
		for (int j = 0; j < face_ids_[i].size(); j++)
		{
			AddEdge(face_ids_[i][j], face_ids_[i][(j + 1) % face_ids_[i].size()]);
		}
	}
}
