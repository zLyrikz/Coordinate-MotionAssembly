#pragma once
#include <vector>
#include <Eigen/Core>
#include "Disassembly/VelocityData.h"

// node is part
//edge is contact
class PartGraph
{
public:
	PartGraph();
	~PartGraph();

	// construction
	void Initialize(int _part_num);
	void AddOnePart();
	void AddOrRemoveEdge(int _part_id1, int _part_id2);
	int AddEdge(int _part_id1, int _part_id2);
	void AddOrRemoveFace(const std::vector<int>& _face_ids, bool _remove = true);
	void MovePartCenter(int _part_id, const Eigen::Vector3d& _translation);
	void RotatePartVelocity(int _part_id, int _axis, double _angle);
	void SetContactEdges(const std::vector<Eigen::Vector2i>& _contact_edges) { contact_edge_ = _contact_edges; }
	void Clear();
	void ReadPartGraph(const std::string& _file);

	// modification
	void RotatePartCenter(int _part_id, Eigen::Vector3d rotCenter, Eigen::Vector3d rotAxis, double rotAngle);
	void ScalePartVelocity(int _part_id, double _facetor);

	// compute more information
	// compute relative velocity of each part pair in contact edge
	void ComputeRelativeVelocity();
	void ComputeRelativeVelocityToFixedParts(const std::vector<int>& _fixed_parts);
	const std::vector<Eigen::Vector3d>* GetRelativeVelocity() const;// compute relative velocity first, by calling ComputeRelativeVelocity()!
	bool GetRelativeVelocityToFixedParts(Eigen::MatrixXd& _part_centers, Eigen::MatrixXd& _end_points) const;// for visualization, starting from part_center_, end at part_center_+relative_velocity_


	int GetPartNum() const;
	Eigen::MatrixXd GetPartCenter() const;
	Eigen::MatrixXd GetPartVelocity() const;
	Eigen::MatrixXi GetContactEdges() const;
	const std::vector<Eigen::Vector3d>* GetPartVelocityPointer() const;
	const std::vector<Eigen::Vector2i>* GetContactEdgesPointer() const;
	const std::vector<Eigen::Vector3d>* GetPartCenterPointer() const { return &part_center_; }
	void GetPartEdgePoints(Eigen::MatrixXd& _starting_points, Eigen::MatrixXd& _end_points) const;
	const std::vector<std::vector<int>>* GetFaceIdsPointer() const { return &face_ids_; }
	void GetRelativeVelocity(int _part_from, int _part_to, Eigen::Vector3d& _relative_velocity) const;// velocity of part_to - part_from

	void SavePartGraph(const std::string& _file) const;

	// for debug
	void IsRespectRelativeVelocity(const VelocityData& _solution) const;// only consider translation

private:
	void UpdateContactEdges();

private:
	int part_num_;
	std::vector<Eigen::Vector3d> part_center_;
	std::vector<Eigen::Vector3d> part_velocity_;
	std::vector<std::vector<int>> face_ids_;// each element is a face's vertices id, the face is a polygon in the graph
	std::vector<Eigen::Vector2i> contact_edge_;// keep first part id < second part id
	std::vector<Eigen::Vector3d> relative_velocity21_;// relative velocity of each part pair in contact edge; relative_velocity_[i]=velocity of part2 - part1 in contact_edge_[i]

	// more information
	std::vector<int> fixed_parts_;
	std::vector<std::vector<Eigen::Vector3d>> part_relative_velocity_;//each element is a part's velocity, relative to fixed parts
};

