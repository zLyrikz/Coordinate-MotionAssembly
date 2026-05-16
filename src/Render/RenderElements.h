#pragma once
#include <vector>
#include <Eigen/Core>

using std::vector;
using std::array;
using Eigen::Vector3d;

// save points and edges information for rendering
class RenderElements
{
public:
	RenderElements();
	~RenderElements();

	void Clear();
	void AddPoint(const Eigen::Vector3d& _point, const Eigen::Vector3d& _color);
	void AddPoint(const Eigen::Vector2d& _point, const Eigen::Vector3d& _color);
	void AddPoints(const vector<Eigen::Vector2d>& _point, const Eigen::Vector3d& _color);
	void AddEdge(const Eigen::Vector3d& _start, const Eigen::Vector3d& _end, const Eigen::Vector3d& _color);
	void AddEdge(const Eigen::Vector2d& _start, const Eigen::Vector2d& _end, const Eigen::Vector3d& _color);
	void AddText(const Eigen::Vector3d& _position, const std::string& _text);

	const Eigen::MatrixXd& GetPoints() const;
	const Eigen::MatrixXd& GetPointColors() const;
	const Eigen::MatrixXd& GetEdgeStarts() const;
	const Eigen::MatrixXd& GetEdgeEnds() const;
	const Eigen::MatrixXd& GetEdgeColors() const;
	const vector<Eigen::VectorXd>& GetTextPositions() const;
	const vector<std::string>& GetTexts() const;

private:
	Eigen::MatrixXd points_;
	Eigen::MatrixXd point_colors_;

	Eigen::MatrixXd edge_start_;
	Eigen::MatrixXd edge_end_;
	Eigen::MatrixXd edge_colors_;

	vector<Eigen::VectorXd> text_positions_;
	vector<std::string> texts_;
};