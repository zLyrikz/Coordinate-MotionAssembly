///////////////////////////////////////////////////////////////
//
// libigl_Render.h
//
//   Rendering various 3D contents with libigl
//
// by Peng Song
//
// 01/Dec/2020
//
//
///////////////////////////////////////////////////////////////


#ifndef _LIBIGL_RENDER_H
#define _LIBIGL_RENDER_H

#include "Mesh/PolyMesh.h"
#include "Disassembly/VelocityData.h"
#include "Modeling/PartGraph.h"
#include "Utility/HelpTypedef.h"
#include "Utility/HelpFunc.h"
#include "Render/RenderElements.h"

//using namespace std;
//using namespace Eigen;
using std::vector;
//using std::string;
using Eigen::VectorXd;
using Eigen::Vector3d;
using Eigen::MatrixXd;
using Eigen::MatrixX3d;
using Eigen::RowVector3d;

class libigl_Render
{
public:

    int groundMeshNum;
    int axesMeshNum;

    int objMeshNum;


public:
    libigl_Render();
    ~libigl_Render();

    /// Render Objects
    void RenderScene(iglViewer &viewer);
    void DrawGround(iglViewer &viewer, Vector3d origin, double size, int gridNum, int sampNum);
    void DrawWorldAxes(iglViewer &viewer, Vector3d origin, double size, int sampNum);

    Eigen::RowVector3d DrawObjModel(iglViewer& viewer, const PolyMesh<double>& polyMesh, 
        bool _naive_triangulation = false, Eigen::RowVector3d* _color = nullptr, bool _is_visible = true);
    void DrawPartGraphOverlay(iglViewer& viewer, int _model_id, const PartGraph& _part_graph) const;
	void DrawOverlay(iglViewer& viewer, int _model_id, const RenderElements& _elements) const;
	void ClearOverlay(iglViewer& viewer, int _model_id) const;

    void UpdateView(iglViewer &viewer);// clear view and only draws the meshes

    /// Show/hide Objects
    void ShowGround(iglViewer &viewer,bool isVisible) const;
    void ShowAxes(iglViewer &viewer, bool isVisible) const;

    void ShowObjModel(iglViewer& viewer, bool isVisible);
    void ShowObjModel(iglViewer &viewer, int _model_id, bool isVisible) ;

    /// Set Camera
    void SetCamera(iglViewer &viewer, float zoom, Vector3f eyePos);
    void UpdateCamera(iglViewer& viewer);

    /// Utility
    void AppendDataToViewer(iglViewer &viewer, vector<iglViewerData> viewerDataList);
    void ClearViewer(iglViewer &viewer);
    void ClearMesh(iglViewer &viewer, int meshNum);
    void SelectMesh(iglViewer &viewer, int _model_id);// also highlight the selected mesh as white color
    void HighlightFaceColor(iglViewer& viewer, int _face_id, const RowVector3d& _color);// the mesh to be highlighted is the selected mesh(viewer.selected_data_index)
    void HighlightFacesColor(iglViewer& viewer, vector<int> _faces_id, const RowVector3d& _color);// the mesh to be highlighted is the selected mesh(viewer.selected_data_index)
    void HighlightFacesColors(iglViewer &viewer, vector<vector<int>> _faces_id, const vector<RowVector3d>& _colors);// the mesh to be highlighted is the selected mesh(viewer.selected_data_index)
    void SetMeshColor(iglViewer &viewer, int _model_id, const RowVector3d& _color);
    void ResetMeshColor(iglViewer &viewer);
	RowVector3d GetMeshColor(int _model_id) const;
    void GetVertices(iglViewer &viewer, int _face_id, vector<Vector3d>& _vertices);
    void MoveFace(iglViewer &viewer, int _model_id, int _face_id, const vector<Vector3d>& _vertex_translations);

private:
    vector<RowVector3d> color_list_{
            RowVector3d(0.9, 0.5, 0.5),   //  1: Red
            RowVector3d(0.4, 0.9, 0.4),   //  2: Green
            RowVector3d(0.4, 0.4, 0.9),   //  3: Blue
            RowVector3d(0.9, 0.9, 0.5),   //  4: Yellow
            RowVector3d(0.7, 0.3, 0.9),   //  5: Purple
            RowVector3d(0.4, 0.9, 0.9),   //  6: Cyan

            RowVector3d(0.9, 0.6, 0.4),   //  7: Orange
            RowVector3d(0.6, 0.6, 0.9),   //  8: Light Blue
            RowVector3d(0.8, 0.8, 0.8),   //  9: Light Gray
            RowVector3d(0.9, 0.3, 0.6),   // 10: Pink
            RowVector3d(0.6, 0.4, 0.3),   // 11: Brown
            RowVector3d(0.9, 0.6, 0.5),   // 12: LightSalmon

            RowVector3d(0.5, 0.2, 0.5),   // 13: Dark Purple
            RowVector3d(0.4, 0.8, 0.7),   // 14: Dark Cyan
            RowVector3d(0.3, 0.4, 0.7),   // 15: Dark Blue
            RowVector3d(0.6, 0.6, 0.3),   // 16: Dark Yellow

			// add 50 more difference nice colors
            RowVector3d(0.2, 0.6, 0.2),   // 17: Dark Green
            RowVector3d(0.7, 0.5, 0.2),   // 18: Olive
            RowVector3d(0.5, 0.3, 0.2),   // 19: Sienna
            RowVector3d(0.3, 0.5, 0.8),   // 20: Steel Blue
            RowVector3d(0.8, 0.4, 0.4),   // 21: Indian Red
            RowVector3d(0.4, 0.7, 0.4),   // 22: Medium Sea Green
            RowVector3d(0.6, 0.4, 0.6),   // 23: Medium Orchid
            RowVector3d(0.9, 0.7, 0.3),   // 24: Gold
            RowVector3d(0.5, 0.5, 0.5),   // 25: Medium Gray
            RowVector3d(0.7, 0.2, 0.5),   // 26: Medium Violet Red
            RowVector3d(0.4, 0.3, 0.2),   // 27: Dark Brown
            RowVector3d(0.8, 0.5, 0.4),   // 28: Coral
            RowVector3d(0.3, 0.6, 0.9),   // 29: Dodger Blue
            RowVector3d(0.9, 0.4, 0.7),   // 30: Hot Pink
            RowVector3d(0.6, 0.7, 0.3),   // 31: Yellow Green
            RowVector3d(0.5, 0.4, 0.7),   // 32: Slate Blue
            RowVector3d(0.7, 0.6, 0.5),   // 33: Tan
			RowVector3d(0.4, 0.5, 0.6),   // 34: Cadet Blue
            RowVector3d(0.8, 0.3, 0.3),   // 35: Fire Brick
            RowVector3d(0.3, 0.7, 0.4),   // 36: Sea Green
            RowVector3d(0.5, 0.2, 0.7),   // 37: Dark Orchid
            RowVector3d(0.9, 0.5, 0.2),   // 38: Dark Orange
            RowVector3d(0.6, 0.6, 0.6),   // 39: Gray
            RowVector3d(0.7, 0.3, 0.4),   // 40: Pale Violet Red
            RowVector3d(0.4, 0.2, 0.2),   // 41: Maroon
            RowVector3d(0.8, 0.6, 0.5),   // 42: Sandy Brown
            RowVector3d(0.2, 0.5, 0.7),   // 43: Light Sea Green
            RowVector3d(0.9, 0.3, 0.4),   // 44: Deep Pink
            RowVector3d(0.5, 0.7, 0.2),   // 45: Chartreuse
            RowVector3d(0.6, 0.3, 0.8),   // 46: Medium Purple
            RowVector3d(0.7, 0.4, 0.3),   // 47: Peru
            RowVector3d(0.3, 0.4, 0.5),   // 48: Slate Gray
            RowVector3d(0.8, 0.2, 0.5),   // 49: Medium Pink
			RowVector3d(0.4, 0.6, 0.3),   // 50: Asparagus
    };
};

#endif //_LIBIGL_RENDER_H
