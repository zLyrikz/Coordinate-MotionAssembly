#include "RandomDesign.h"
#include "Disassembly/NonSequentialTest.h"
#include "Utility/HelpFunc.h"
#include <iostream>
using std::cout;
using std::endl;
RandomDesign::RandomDesign(const BaseSurface* _original_base_surface, const std::vector<std::vector<int>>* _original_parts_faces,
	double _lp_tolerance, double _tolerance_t, double _rank_tolerance, double _tolerance_velocity):
	original_base_surface_ (_original_base_surface), original_parts_faces_(_original_parts_faces)
{
	SetTolerance(_lp_tolerance, _tolerance_t, _rank_tolerance, _tolerance_velocity);

	// copy the base surface and parts faces
	base_surface_ = *_original_base_surface;
	parts_faces_ = *_original_parts_faces;

	// initialize the shell assembly
	shell_assembly_.SetBaseSurface(&base_surface_);
	shell_assembly_.SetParts(parts_faces_);
}

RandomDesign::~RandomDesign()
{
}

void RandomDesign::SetTolerance(double _lp_tolerance, double _tolerance_t, double _rank_tolerance, double _tolerance_velocity)
{
	lp_tolerance_ = _lp_tolerance;
	tolerance_t_ = _tolerance_t;
	rank_tolerance_ = _rank_tolerance;
	tolerance_velocity_norm_ = _tolerance_velocity;
}


void RandomDesign::Search(vector<shared_ptr<PolyMesh<double>>>& _out_parts)
{
	// ++==================================================================================
	// parameters
	std::array<double, 2> tilt_angle_interval = { -M_PI / 3.0, M_PI / 3.0 };
	int angle_sample_number = 1000;
	bool crop_collision = false;

	double offset_distance = 0.3;
	int fixed_part = 0;

	// ++==================================================================================

	const OpenPolyMesh& base_mesh = *base_surface_.GetBaseSurface();
	int number_edge = base_mesh.n_edges();

	// randomly sample the tilt angle in the range of [tilt_angle_interval[0], tilt_angle_interval[1]]
	//std::srand(std::time({}));
	std::srand(0);
	int count_deadlock = 0;
	int count_non_sequential = 0;
	int count_other = 0;
	int count_part_invalid = 0;
	for (int iSample = 0; iSample < angle_sample_number; ++iSample)
	{
		cout << endl << iSample << "====================================================================Sample BEGINS " << endl;

		std::vector<double> tilt_angle(number_edge);
		for (int i = 0; i < number_edge; ++i)
		{
			double angle = tilt_angle_interval[0] + (tilt_angle_interval[1] - tilt_angle_interval[0]) * ((double)rand() / RAND_MAX);
			tilt_angle[i] = angle;
			//cout << "tilt angle: " << angle << endl;
		}

		base_surface_.SetTiltAngle_UpdateOffsetDirection(tilt_angle);

		RenderElements render_elements;
		bool is_part_valid = shell_assembly_.ComputePartGeometry(offset_distance, crop_collision, render_elements);
		if (!is_part_valid)
		{
			count_part_invalid++;
			cout << "Sample " << iSample << " is invalid, skip this sample" << endl;
			continue;
		}
		vector<OpenPolyMesh> parts_geometry;
		shell_assembly_.GetPartGeometry(parts_geometry);
		// use ConvertOpenMeshToPolyMesh for testing
		vector<shared_ptr<PolyMesh<double>>> parts_geometry_PolyMeshtype;

		for (int iPart = 0; iPart < parts_geometry.size(); ++iPart)
		{
			shared_ptr<PolyMesh<double>> polyMesh = make_shared<PolyMesh<double>>();
			ConvertOpenMeshToPolyMesh(parts_geometry[iPart], *polyMesh);
			parts_geometry_PolyMeshtype.push_back(polyMesh);
		}


		std::shared_ptr<NonSequentialTest> test_it;
		test_it = make_shared<NonSequentialTest>(parts_geometry_PolyMeshtype, lp_tolerance_, tolerance_t_, rank_tolerance_, tolerance_velocity_norm_);
		
		test_it->SetFixedPart(fixed_part);
		NonSequentialTest::AssemblyType assembly_type = test_it->Test();
		//test_it->GetSolution(solution_velocity);
		if (assembly_type == NonSequentialTest::AssemblyType::Deadlock)
		{
			count_deadlock++;
		}
		else if (assembly_type == NonSequentialTest::AssemblyType::NonSequential)
		{
			count_non_sequential++;
			_out_parts = parts_geometry_PolyMeshtype;

		}
		else
		{
			count_other++;
		}

		cout << iSample << "====================================================================Sample ENDS " << endl <<endl;
	}

	cout << "count_deadlock=" << count_deadlock << endl;
	cout << "count_non_sequential=" << count_non_sequential << endl;
	cout << "count_other=" << count_other << endl;
	cout << "count_part_invalid=" << count_part_invalid << endl;
}
