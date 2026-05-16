#include "RenderElements.h"

RenderElements::RenderElements()
{
	Clear();
}

RenderElements::~RenderElements()
{
}

void RenderElements::Clear()
{
	// clear all the data
	points_.resize(0, 3);
	point_colors_.resize(0, 3);
	edge_start_.resize(0, 3);
	edge_end_.resize(0, 3);
	edge_colors_.resize(0, 3);
	text_positions_.clear();
	texts_.clear();
}

void RenderElements::AddPoint(const Eigen::Vector3d& _point, const Eigen::Vector3d& _color)
{
	// add a point
	points_.conservativeResize(points_.rows() + 1, Eigen::NoChange);
	points_.row(points_.rows() - 1) = _point.transpose();
	point_colors_.conservativeResize(point_colors_.rows() + 1, Eigen::NoChange);
	point_colors_.row(point_colors_.rows() - 1) = _color.transpose();
}

void RenderElements::AddPoint(const Eigen::Vector2d& _point, const Eigen::Vector3d& _color)
{
	Eigen::Vector3d point_3d(_point(0), _point(1), 0.0);
	AddPoint(point_3d, _color);
}

void RenderElements::AddPoints(const vector<Eigen::Vector2d>& _point, const Eigen::Vector3d& _color)
{
	for (const Eigen::Vector2d& point : _point)
	{
		AddPoint(point, _color);
	}
}

void RenderElements::AddEdge(const Eigen::Vector3d& _start, const Eigen::Vector3d& _end, const Eigen::Vector3d& _color)
{
	// add an edge
	edge_start_.conservativeResize(edge_start_.rows() + 1, Eigen::NoChange);
	edge_start_.row(edge_start_.rows() - 1) = _start.transpose();
	edge_end_.conservativeResize(edge_end_.rows() + 1, Eigen::NoChange);
	edge_end_.row(edge_end_.rows() - 1) = _end.transpose();
	edge_colors_.conservativeResize(edge_colors_.rows() + 1, Eigen::NoChange);
	edge_colors_.row(edge_colors_.rows() - 1) = _color.transpose();
}

void RenderElements::AddEdge(const Eigen::Vector2d& _start, const Eigen::Vector2d& _end, const Eigen::Vector3d& _color)
{
	Eigen::Vector3d start_3d(_start(0), _start(1), 0.0);
	Eigen::Vector3d end_3d(_end(0), _end(1), 0.0);
	AddEdge(start_3d, end_3d, _color);
}

void RenderElements::AddText(const Eigen::Vector3d& _position, const std::string& _text)
{
	text_positions_.push_back(_position);
	texts_.push_back(_text);
}

const Eigen::MatrixXd& RenderElements::GetPoints() const
{
	return points_;
}

const Eigen::MatrixXd& RenderElements::GetPointColors() const
{
	return point_colors_;
}

const Eigen::MatrixXd& RenderElements::GetEdgeStarts() const
{
	return edge_start_;
}

const Eigen::MatrixXd& RenderElements::GetEdgeEnds() const
{
	return edge_end_;
}

const Eigen::MatrixXd& RenderElements::GetEdgeColors() const
{
	return edge_colors_;
}

const vector<Eigen::VectorXd>& RenderElements::GetTextPositions() const
{
	return text_positions_;
}

const vector<std::string>& RenderElements::GetTexts() const
{
	return texts_;
}

