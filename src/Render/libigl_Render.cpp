///////////////////////////////////////////////////////////////
//
// libigl_Render.cpp
//
//   Rendering various 3D contents with libigl
//
// by Peng Song
//
// 01/Dec/2020
//
//
///////////////////////////////////////////////////////////////


#include <utility>
#include <vector>
#include <Eigen/Eigen>
#include "libigl_Render.h"
#include "Mesh/MeshObject.h"
#include "Utility/HelpFunc.h"
#include "Utility/tinycolormap.hpp"
using std::cout;
using std::endl;
using Eigen::RowVector3d;
using meshhelp::MeshObject;

///=========================================================================================///
///                                        Initialization
///=========================================================================================///

libigl_Render::libigl_Render()
{
    groundMeshNum = 0;
    axesMeshNum = 0;

    objMeshNum = 0;
}

libigl_Render::~libigl_Render()
{

}

///=========================================================================================///
///                                       Render Objects
///=========================================================================================///

void libigl_Render::RenderScene(iglViewer &viewer)
{
//    DrawMechanism(viewer, std::move(myViewerData)); // We have to draw mechanism first (for animating it properly)
    DrawGround(viewer, Vector3d(0,0,0), 4.0, 10, 10);
    DrawWorldAxes(viewer, Vector3d(0,0,0), 2.0, 20);

    //DrawMeshForDebug(viewer);
}

void libigl_Render::DrawGround(iglViewer &viewer, Vector3d origin, double size, int gridNum, int sampNum)
{
    MeshObject meshObject;
    vector<igl::opengl::ViewerData> viewerDataList =  meshObject.CreateGround(std::move(origin), size, gridNum, sampNum);

    AppendDataToViewer( viewer, viewerDataList );

    groundMeshNum = viewerDataList.size();
    cout << "groundMeshNum=" << groundMeshNum << endl;
}

void libigl_Render::DrawWorldAxes(iglViewer &viewer, Vector3d origin, double size, int sampNum)
{
    MeshObject meshObject;
    vector<igl::opengl::ViewerData> viewerDataList =  meshObject.CreateAxes(std::move(origin), size, sampNum);

    AppendDataToViewer( viewer, viewerDataList );

    axesMeshNum = viewerDataList.size();
    cout << "axesMeshNum=" << axesMeshNum << endl;
}

Eigen::RowVector3d libigl_Render::DrawObjModel(iglViewer& viewer, const PolyMesh<double>& polyMesh, 
    bool _naive_triangulation, Eigen::RowVector3d* _color, bool _is_visible)
{
    /// Prepare the triangle surface data
    MatrixXd verM;
    MatrixXi triM;

    //PolyMesh2Matrix(polyMesh, verM, triM);
    Eigen::VectorXi triangle2poly_id;
    if (_naive_triangulation)
    {
		polyMesh.convertPosToEigenMeshNaive(verM, triM, triangle2poly_id);
    }
    else
    {
        polyMesh.convertPosToEigenMesh(verM, triM, triangle2poly_id);
    }

    /// Draw object
    MeshObject meshObject;

    Eigen::MatrixXd color(1, 3);
    color <<0.5, 0.5, 0.5;
	// if color is given, insert it to color_list_
	if (_color != nullptr)
	{
        color = *_color;
        if (objMeshNum < color_list_.size())
        {
            color_list_[objMeshNum] = *_color;
        }
        else
        {
            color_list_.push_back(*_color);
		}
	}
    if (objMeshNum < color_list_.size())
    {
        color = color_list_[objMeshNum];
    }
	// convert verM and triM to Eigen::MatrixX3d and Eigen::MatrixX3i
	Eigen::MatrixX3d verM_eigen(verM.rows(), 3);
	Eigen::MatrixX3i triM_eigen(triM.rows(), 3);
	for (int i = 0; i < verM.rows(); i++)
	{
		verM_eigen.row(i) = verM.row(i);
	}
	for (int i = 0; i < triM.rows(); i++)
	{
		triM_eigen.row(i) = triM.row(i);
	}
    vector<igl::opengl::ViewerData> viewerDataList = meshObject.CreateObjModel(verM_eigen, triM_eigen, color);// add only one model here

    AppendDataToViewer(viewer, viewerDataList);

    viewer.data_list[viewer.data_list.size() - 1].is_visible = _is_visible;

    

    //objMeshNum = viewerDataList.size();
    objMeshNum++;

	return color;
}

void libigl_Render::DrawPartGraphOverlay(iglViewer& viewer, int _model_id, const PartGraph& _part_graph) const
{
    if (objMeshNum <= _model_id)
    {
        cout << "Error libigl_Render::DrawPartGraphOverlay: The model id is out of range!" << endl;
        return;
    }

    int data_id = groundMeshNum + axesMeshNum + 1 + _model_id;
    Eigen::MatrixXd part_center = _part_graph.GetPartCenter();
    //viewer.data_list[data_id].show_lines = true;
    viewer.data_list[data_id].set_points(part_center, RowVector3d(1.0, 0.0, 0.0));
    viewer.data_list[data_id].set_edges_from_vector_field(part_center, _part_graph.GetPartVelocity(), RowVector3d(0.0, 0.0, 1.0));
    Eigen::MatrixXd starting_points, end_points;
    _part_graph.GetPartEdgePoints(starting_points, end_points);
    viewer.data_list[data_id].add_edges(starting_points, end_points, RowVector3d(0.0, 1.0, 0.0));

    // draw relative velocity to fixed parts
    Eigen::MatrixXd part_centers, relative_velocity_points;
    if (_part_graph.GetRelativeVelocityToFixedParts(part_centers, relative_velocity_points))
    {
		viewer.data_list[data_id].add_edges(part_centers, relative_velocity_points, RowVector3d(1.0, 0.0, 1.0));
	}

    // label the part id
    std::vector<std::string> labels(_part_graph.GetPartNum());
    for (int i = 0; i < _part_graph.GetPartNum(); i++)
    {
		labels[i] = std::to_string(i);
	}
    Eigen::MatrixXd part_center_offset = part_center;
    for (int i = 0; i < _part_graph.GetPartNum(); i++)
    {
        part_center_offset.row(i) += Eigen::Vector3d(0.02, 0.02, 0.02);
    }
    viewer.data_list[data_id].clear_labels();
    for (int i = 0; i < _part_graph.GetPartNum(); i++)
    {
		viewer.data_list[data_id].add_label(part_center_offset.row(i), labels[i]);
	}
    //viewer.data_list[data_id].set_labels(part_center_offset, labels);// this somehow not working

    viewer.data_list[data_id].show_custom_labels = true;

}

void libigl_Render::DrawOverlay(iglViewer& viewer, int _model_id, const RenderElements& _elements) const
{
	if (objMeshNum <= _model_id)
	{
		cout << "Error libigl_Render::DrawOverlay: The model id is out of range!" << endl;
		return;
	}
	int data_id = groundMeshNum + axesMeshNum + 1 + _model_id;
	viewer.data_list[data_id].add_points(_elements.GetPoints(), _elements.GetPointColors());
	viewer.data_list[data_id].add_edges(_elements.GetEdgeStarts(), _elements.GetEdgeEnds(), _elements.GetEdgeColors());
	const vector<Eigen::VectorXd>& text_positions = _elements.GetTextPositions();
	const vector<std::string>& text_strings = _elements.GetTexts();
    if (text_positions.size() == text_strings.size())
    {
        if (text_positions.size() > 0)
        {
            for (int i = 0; i < text_positions.size(); i++)
            {
                viewer.data_list[data_id].add_label(text_positions[i].transpose(), text_strings[i]);
            }
		}
    }
}

void libigl_Render::ClearOverlay(iglViewer& viewer, int _model_id) const
{
	if (objMeshNum <= _model_id)
	{
		cout << "Error libigl_Render::ClearOverlay: The model id is out of range!" << endl;
		return;
	}
	int data_id = groundMeshNum + axesMeshNum + 1 + _model_id;
    viewer.data_list[data_id].clear_edges();
    viewer.data_list[data_id].clear_labels();
	viewer.data_list[data_id].clear_points();
}

void libigl_Render::UpdateView(iglViewer& viewer)
{
    // Clear the screen
    glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
    for (int i = 0; i < objMeshNum; i++)
    {
        viewer.core().draw(viewer.data_list[groundMeshNum + axesMeshNum + 1 + i]);
    }
    // Swap buffers to update the view
    glfwSwapBuffers(viewer.window);
}

///=========================================================================================///
///                                     Show/hide Objects
///=========================================================================================///


void libigl_Render::ShowGround(iglViewer &viewer, bool isVisible) const
{
    for(int i = 0; i <= groundMeshNum; i++)
    {
        viewer.data_list[i].is_visible = isVisible;
    }
}

void libigl_Render::ShowAxes(iglViewer &viewer, bool isVisible) const
{
    for(int i = groundMeshNum + 1; i <= (groundMeshNum + axesMeshNum); i++)
    {
        viewer.data_list[i].is_visible = isVisible;
    }
}

void libigl_Render::ShowObjModel(iglViewer &viewer, bool isVisible)
{
    if (objMeshNum == 0)
        return;

    for(int i = groundMeshNum + axesMeshNum + 1; i <= (groundMeshNum + axesMeshNum + objMeshNum); i++)
    {
        viewer.data_list[i].is_visible = isVisible;
    }
}

void libigl_Render::ShowObjModel(iglViewer& viewer, int _model_id, bool isVisible)
{
    if (objMeshNum <= _model_id)
    {
        cout << "Error: The model id is out of range!" << endl;
        return;
    }

    viewer.data_list[groundMeshNum + axesMeshNum + 1 + _model_id].is_visible = isVisible;
}

///=========================================================================================///
///                                        Set Camera
///=========================================================================================///

void libigl_Render::SetCamera(iglViewer &viewer, float zoom, Vector3f eyePos)
{
    // change the camera parameters here
    // the rest of the parameters can be found at line 127(ViewerCore.h)

    viewer.core().camera_zoom  =  zoom;
    viewer.core().camera_eye   =  eyePos;// this is camera position
    // camera center is camera look position
}

void libigl_Render::UpdateCamera(iglViewer& viewer)
{
    //cout << "viewer.data_list.size()=" << viewer.data_list.size() << endl;
    int num_all_mesh_vertices = 0;
    std::vector<int> num_meshes_vertices(objMeshNum);
    for (int iMesh = 0; iMesh < objMeshNum; ++iMesh)
    {
        num_meshes_vertices[iMesh] = viewer.data_list[viewer.data_list.size() - 1 - iMesh].V.rows();
        num_all_mesh_vertices += num_meshes_vertices[iMesh];
    }
    //cout << "num_all_mesh_vertices=" << num_all_mesh_vertices << endl;

    Eigen::MatrixXd all_mesh_vertices(num_all_mesh_vertices, 3);
    int count_vertices = 0;
    for (int iMesh = 0; iMesh < objMeshNum; ++iMesh)
    {
        all_mesh_vertices.block(count_vertices, 0, num_meshes_vertices[iMesh], 3) = viewer.data_list[viewer.data_list.size() - 1 - iMesh].V;
        count_vertices += num_meshes_vertices[iMesh];
    }

    Eigen::Vector3d bounding_box_min;
    Eigen::Vector3d bounding_box_max;
    ComputePointsBoundingBox(all_mesh_vertices, bounding_box_min, bounding_box_max);
    Eigen::Vector3d bounding_box_centre = (bounding_box_min + bounding_box_max) / 2.0;
    //cout << "bounding_box_centre=" << bounding_box_centre << endl;
    //cout << "bounding_box_max=" << bounding_box_max << endl;
    
    viewer.core().camera_center = Eigen::Vector3f(bounding_box_centre[0], bounding_box_centre[1], bounding_box_centre[2]);// camera center is camera look position
    Eigen::Vector3d bounding_box_size = bounding_box_max- bounding_box_min;
    double max_half_size = bounding_box_size.maxCoeff() / 2.0;
    viewer.core().camera_eye = viewer.core().camera_center + 4.0*Eigen::Vector3f(max_half_size, max_half_size, max_half_size);// this is camera position

    //Eigen::MatrixXd bounding_box_max_min(2, 3);
    //bounding_box_max_min.block(0, 0, 1, 3) = bounding_box_min.transpose();
    //bounding_box_max_min.block(1, 0, 1, 3) = bounding_box_max.transpose();
    //viewer.core().align_camera_center(bounding_box_max_min);// somehow not working


}




///=========================================================================================///
///                                        Ground
///=========================================================================================///

void libigl_Render::AppendDataToViewer(iglViewer &viewer, vector<igl::opengl::ViewerData> viewerDataList)
{
    for (const auto & i : viewerDataList)
    {
        viewer.data_list.push_back( i );
    }
    viewer.selected_data_index = viewer.data_list.size() - 1;
}

void libigl_Render::ClearViewer(iglViewer &viewer)
{
    if ( objMeshNum != 0)
    {
        ClearMesh(viewer, objMeshNum);

        objMeshNum = 0;
    }
}

// Clear last N meshes added to viewerDataList recently
void libigl_Render::ClearMesh(iglViewer &viewer,int meshNum)
{
    for (int i = 0; i < meshNum; i++)
    {
        viewer.selected_data_index = viewer.data_list.size()-1;
        viewer.erase_mesh(viewer.selected_data_index);
        viewer.data(viewer.selected_data_index).clear();
    }
}

void libigl_Render::SelectMesh(iglViewer& viewer, int _model_id)
{
    if (objMeshNum <= _model_id)
    {
		cout << "Error: The model id is out of range!" << endl;
		return;
	}
    viewer.selected_data_index = groundMeshNum + axesMeshNum + 1 + _model_id;
    ResetMeshColor(viewer);
    SetMeshColor(viewer, _model_id, RowVector3d(1.0, 1.0, 1.0));
}

void libigl_Render::HighlightFaceColor(iglViewer& viewer, int _face_id, const RowVector3d& _color)
{

    //set mesh color white and change one face color
    MatrixXd C(viewer.data().F.rows(), 3);
    for (int i = 0; i < viewer.data().F.rows(); ++i)
    {
        C(i, 0) = 1.0;
        C(i, 1) = 1.0;
        C(i, 2) = 1.0;
    }
    C.row(_face_id) = _color;
    viewer.data().set_colors(C);

}

void libigl_Render::HighlightFacesColor(iglViewer& viewer, vector<int> _faces_id, const RowVector3d& _color)
{
    //set mesh color white and change selected faces color
	MatrixXd C(viewer.data().F.rows(), 3);
    for (int i = 0; i < viewer.data().F.rows(); ++i)
    {
		C(i, 0) = 1.0;
		C(i, 1) = 1.0;
		C(i, 2) = 1.0;
	}
    for (int i = 0; i < _faces_id.size(); ++i)
    {
		C.row(_faces_id[i]) = _color;
	}
	viewer.data().set_colors(C);
}

void libigl_Render::HighlightFacesColors(iglViewer& viewer, vector<vector<int>> _faces_id, const vector<RowVector3d>& _colors)
{
	//set mesh color white and change selected faces color
	MatrixXd C(viewer.data().F.rows(), 3);
	for (int i = 0; i < viewer.data().F.rows(); ++i)
	{
		C(i, 0) = 1.0;
		C(i, 1) = 1.0;
		C(i, 2) = 1.0;
	}
	for (int i = 0; i < _faces_id.size(); ++i)
	{
		for (int j = 0; j < _faces_id[i].size(); ++j)
		{
			C.row(_faces_id[i][j]) = _colors[i];
		}
	}
	viewer.data().set_colors(C);
}

void libigl_Render::SetMeshColor(iglViewer& viewer, int _model_id, const RowVector3d& _color)
{
    if (objMeshNum <= _model_id)
    {
		cout << "Error: The model id is out of range!" << endl;
		return;
	}

	MatrixXd C(viewer.data_list[groundMeshNum + axesMeshNum + 1 + _model_id].F.rows(), 3);
    for (int i = 0; i < viewer.data_list[groundMeshNum + axesMeshNum + 1 + _model_id].F.rows(); ++i)
    {
		C(i, 0) = _color[0];
		C(i, 1) = _color[1];
		C(i, 2) = _color[2];
	}
	viewer.data_list[groundMeshNum + axesMeshNum + 1 + _model_id].set_colors(C);
}

void libigl_Render::ResetMeshColor(iglViewer& viewer)
{
    for (int i = 0; i < objMeshNum; i++)
    {
        int data_id = groundMeshNum + axesMeshNum + 1 + i;
        RowVector3d color(0.5, 0.5, 0.5);
        if (objMeshNum < color_list_.size())
        {
            color = color_list_[i];
        }
        MatrixXd C(viewer.data_list[data_id].F.rows(), 3);
        for (int i = 0; i < viewer.data_list[data_id].F.rows(); ++i)
        {
            C(i, 0) = color[0];
            C(i, 1) = color[1];
            C(i, 2) = color[2];
        }

        viewer.data_list[data_id].set_colors(C);
    }
}

RowVector3d libigl_Render::GetMeshColor(int _model_id) const
{
	if (objMeshNum <= _model_id)
	{
		return RowVector3d(0.5, 0.5, 0.5);	
	}
	if (_model_id < color_list_.size())
	{
		return color_list_[_model_id];
	}
	else
	{
		//cout << "Warning: The model id is out of range for color list!" << endl;
		return RowVector3d(0.5, 0.5, 0.5);
	}
}

void libigl_Render::GetVertices(iglViewer& viewer, int _face_id, vector<Vector3d>& _vertices)
{
    _vertices.clear();
    for (int i = 0; i < 3; i++)
    {
		int vertex_id = viewer.data().F(_face_id, i);
		_vertices.push_back(viewer.data().V.row(vertex_id).transpose());
	}
}

void libigl_Render::MoveFace(iglViewer& viewer, int _model_id, int _face_id, const vector<Vector3d>& _vertex_translations)
{
    if (objMeshNum <= _model_id)
    {
		cout << "Error libigl_Render::MoveFace: The model id is out of range!" << endl;
		return;
	}

	MatrixXd V = viewer.data_list[groundMeshNum + axesMeshNum + 1 + _model_id].V;
	MatrixXi F = viewer.data_list[groundMeshNum + axesMeshNum + 1 + _model_id].F;

    for (int i = 0; i < 3; i++)
    {
		int vertex_id = F(_face_id, i);
		V.row(vertex_id) += _vertex_translations[i];
	}

	viewer.data_list[groundMeshNum + axesMeshNum + 1 + _model_id].set_vertices(V);
}
