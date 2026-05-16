#pragma once
#include "libigl_Render.h"
#include "Disassembly/VelocityData.h"
#include "Mesh/PolyMesh.h"
#include "Modeling/PartGraph.h"
#include "Utility/HelpTypedef.h"

class PuzzleVisualizer
{
public:
	PuzzleVisualizer();
	~PuzzleVisualizer();

	// animation
	void Disassemble(int _frame, iglViewer& _viewer, const libigl_Render& _render, const vector<shared_ptr<PolyMesh<double>>>& _mesh_list,
		const VelocityData& _velocity, bool _ignore_small_rotation = true, vector<Eigen::RowVector3d>* colors = nullptr, double _tolerance_velocity = 1e-5, vector<bool>* meshList_isNaiveTriangulation = nullptr) const;
	void MovePartGraph(int _frame, const PartGraph& _part_graph, PartGraph& _part_graph_moved,
		const VelocityData& _velocity, bool _ignore_small_rotation = true, double _tolerance_velocity = 1e-5) const;

	void ScaleVelocityData(VelocityData& _velocity, double _scale = 1.0, double _tolerance_velocity = 1e-5) const;

private:
	double delta_t_ = 0.0002;//0.001
};

