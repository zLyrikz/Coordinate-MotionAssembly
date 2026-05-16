#pragma once
#include "Modeling/BaseSurface.h"
#include "Modeling/ShellAssembly.h"
#include "Mesh/PolyMesh.h"
#include <memory>
#include <vector>
class RandomDesign
{
public:
	RandomDesign(const BaseSurface* _original_base_surface, const std::vector<std::vector<int>>* _original_parts_faces,
		double _lp_tolerance = 1e-5, double _tolerance_t = 1e-4, double _rank_tolerance = 1e-5, double _tolerance_velocity = 1e-5);
	~RandomDesign();

	void SetTolerance(double _lp_tolerance, double _tolerance_t, double _rank_tolerance, double _tolerance_velocity);

	void Search(std::vector<std::shared_ptr<PolyMesh<double>>>& _out_parts);

private:
	const BaseSurface* original_base_surface_;
	const std::vector<std::vector<int>>* original_parts_faces_;
	double lp_tolerance_;
	double tolerance_t_;
	double rank_tolerance_;
	double tolerance_velocity_norm_;

	BaseSurface base_surface_;
	std::vector<std::vector<int>> parts_faces_;
	ShellAssembly shell_assembly_;
};

