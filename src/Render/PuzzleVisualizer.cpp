#include "PuzzleVisualizer.h"
#include <iostream>
using std::cout;
using std::endl;
PuzzleVisualizer::PuzzleVisualizer()
{
}

PuzzleVisualizer::~PuzzleVisualizer()
{
}

void PuzzleVisualizer::Disassemble(int _frame, iglViewer& _viewer, const libigl_Render& _render, const vector<shared_ptr<PolyMesh<double>>>& _mesh_list,
    const VelocityData& _velocity, bool _ignore_small_rotation, vector<Eigen::RowVector3d>* colors, double _tolerance_velocity, vector<bool>* meshList_isNaiveTriangulation) const
{
    if (_velocity.traslation.size() == _mesh_list.size())
    {
        // scale the velocity to a resonable norm for better animation
        VelocityData scaled_velocity = _velocity;
        ScaleVelocityData(scaled_velocity, 1.0, _tolerance_velocity);

        double delta_t = delta_t_;
        double t = _frame * delta_t;// current time 
        for (int i = 0; i < _mesh_list.size(); i++) 
        {
            //PolyMesh<double> mesh = *_mesh_list[i];
            PolyMesh<double> mesh;
			bool is_naive_triangulation = true;
			if (meshList_isNaiveTriangulation != nullptr && i < meshList_isNaiveTriangulation->size())
			{
				is_naive_triangulation = (*meshList_isNaiveTriangulation)[i];
			}
            _mesh_list[i]->convertToTriMesh(mesh, is_naive_triangulation);

            bool count_in_rotation = true;
            if (_ignore_small_rotation && scaled_velocity.rotation[i].norm() < 1e-5)
            {
                count_in_rotation = false; 
            }
            if (count_in_rotation)
            {
                double rotate_angle_rad = t * scaled_velocity.rotation[i].norm();// rad
                double rotate_angle = rotate_angle_rad / M_PI * 180.0;
                mesh.rotateMesh(scaled_velocity.center[i], scaled_velocity.rotation[i].normalized(), rotate_angle);
            }

            mesh.translateMesh(scaled_velocity.traslation[i] * t);

            Eigen::MatrixXd verM;
            Eigen::MatrixXi triM;
            Eigen::VectorXi triangle2poly_id;
            mesh.convertPosToEigenMeshNaive(verM, triM, triangle2poly_id);

            _viewer.data_list[_viewer.data_list.size() - _mesh_list.size() + i].clear();
            //_viewer.data_list[_viewer.data_list.size() - _mesh_list.size() + i].set_vertices(verM);
            _viewer.data_list[_viewer.data_list.size() - _mesh_list.size() + i].set_mesh(verM, triM);
            _viewer.data_list[_viewer.data_list.size() - _mesh_list.size() + i].compute_normals();
            MatrixXd C(triM.rows(), 3);
            RowVector3d color(0.5, 0.5, 0.5);
            if (colors != nullptr && i < colors->size())
            {
                color = (*colors)[i];
			}
            else
            {
                color = _render.GetMeshColor(i);
                if (meshList_isNaiveTriangulation == nullptr)
                {
                    // this is a hack, but works for now
                    // Becasue when meshList_isNaiveTriangulation == nullptr, 
                    // the input mesh_list should be partMeshlist, and there is one more mesh(global shape) not included
                    // shift the color index by 1 to keep consistency with the static scene render color
                    color = _render.GetMeshColor(i + 1);

                }
            }
            for (int i = 0; i < triM.rows(); ++i)
            {
                C(i, 0) = color[0];
                C(i, 1) = color[1];
                C(i, 2) = color[2];
            }
            _viewer.data_list[_viewer.data_list.size() - _mesh_list.size() + i].set_colors(C);
            _viewer.data_list[_viewer.data_list.size() - _mesh_list.size() + i].set_face_based(true);
			_viewer.data_list[_viewer.data_list.size() - _mesh_list.size() + i].double_sided = true;
        }
    }
    else
    {
        cout << "WARNING PuzzleVisualizer::Disassemble _velocity and mesh list size inconsistent" << endl;
    }
}

void PuzzleVisualizer::MovePartGraph(int _frame, const PartGraph& _part_graph, PartGraph& _part_graph_moved,
    const VelocityData& _velocity, bool _ignore_small_rotation, double _tolerance_velocity) const
{
    if (_velocity.traslation.size() == _part_graph.GetPartNum())
    {
		// scale the velocity to a resonable norm for better animation
		VelocityData scaled_velocity = _velocity;
		ScaleVelocityData(scaled_velocity, 1.0, _tolerance_velocity);

        _part_graph_moved = _part_graph;

		double t = _frame * delta_t_;// current time 
        for (int i = 0; i < _part_graph.GetPartNum(); i++)
        {
			bool count_in_rotation = true;
            if (_ignore_small_rotation && scaled_velocity.rotation[i].norm() < 1e-5)
            {
				count_in_rotation = false;
			}
            if (count_in_rotation)
            {
                double rotate_angle_rad = t * scaled_velocity.rotation[i].norm();// rad
                double rotate_angle = rotate_angle_rad / M_PI * 180.0;
				_part_graph_moved.RotatePartCenter(i, scaled_velocity.center[i], scaled_velocity.rotation[i].normalized(), rotate_angle);
			}

            _part_graph_moved.MovePartCenter(i, scaled_velocity.traslation[i] * t);
		}
	}
    else
    {
		cout << "WARNING PuzzleVisualizer::MovePartGraph _velocity and part graph size inconsistent" << endl;
	}
}

void PuzzleVisualizer::ScaleVelocityData(VelocityData& _velocity, double _scale, double _tolerance_velocity) const
{
    double average_norm = 0.0;
    for (int iPart = 0; iPart < _velocity.center.size(); ++iPart)
    {
        Eigen::VectorXd velocity;
        velocity.resize(6);
        velocity[0] = _velocity.traslation[iPart][0];
        velocity[1] = _velocity.traslation[iPart][1];
        velocity[2] = _velocity.traslation[iPart][2];
        velocity[3] = _velocity.rotation[iPart][0];
        velocity[4] = _velocity.rotation[iPart][1];
        velocity[5] = _velocity.rotation[iPart][2];
        average_norm += velocity.norm();
    }
    average_norm /= double(_velocity.center.size());
    double scale = 1.0;
    if (average_norm > _tolerance_velocity)// velocity is large enough
    {
        scale = _scale / average_norm;
    }

    for (int iPart = 0; iPart < _velocity.center.size(); ++iPart)
    {
        _velocity.traslation[iPart] *= scale;
        _velocity.rotation[iPart] *= scale;
    }
}
