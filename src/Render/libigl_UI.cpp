#include "libigl_UI.h"
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>
#include <filesystem>
#include <igl/opengl/glfw/imgui/ImGuiMenu.h>
#include <igl/opengl/glfw/imgui/ImGuiHelpers.h>
#include <igl/per_vertex_normals.h>
#include <igl/signed_distance.h>
#include <igl/offset_surface.h>
#include <igl/parallel_for.h>
#include "Mesh\PolyMesh.h"
#include "Mesh\Polygon.h"
#include "Mesh/MeshBoolean.h"
#include "Disassembly\ContactGraph.h"
#include "Disassembly/UniqueSolutionTest.h"
#include "Modeling/PartGraph.h"
#include "Modeling/BaseSurface.h"
#include "Modeling/ShellAssembly.h"
#include "Modeling/SpacePartition.h"
#include "Modeling/ContactModel.h"
#include "Design/FaceCluster.h"
#include "Design/DistributeUncertainFace.h"
#include "Design/PenroseContact.h"
#include "Design/SurfaceContactInfo.h"
#include "Design/CoordinateDeformInfo.h"
#include "Design/RotationSearchInfo.h"
#include "Design/InitialPosition.h"
#include "Design/GeneralKeySearchInfo.h"
#include "Design/GeneralKeySearch.h"
#include "Design/BaseCorefine.h"
#include "Design/RankContacts.h"
#include "Design/FragileTest.h"
#include "Design/ContactFragileTest.h"
#include "Utility\HelpTypedef.h"
#include "Utility\HelpFunc.h"
#include "Utility/tinycolormap.hpp"
#include "Utility/MyHelper.h"
#include "Render\libigl_Render.h"
#include "Render/PuzzleVisualizer.h"
#include "Render/CapturePlugin.h"
#include <OpenMesh/Core/IO/MeshIO.hh>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <chrono>
#include <utility>
#include <string>

typedef CGAL::Exact_predicates_inexact_constructions_kernel K2;
typedef CGAL::Surface_mesh<K2::Point_3> SurfaceMeshExact;
typedef boost::graph_traits<SurfaceMeshExact>::vertex_descriptor vertex_descriptor_exact;
typedef boost::graph_traits<SurfaceMeshExact>::edge_descriptor edge_descriptor_exact;
typedef boost::graph_traits<SurfaceMeshExact>::halfedge_descriptor halfedge_descriptor_exact;
typedef boost::graph_traits<SurfaceMeshExact>::face_descriptor face_descriptor_exact;


using std::setw;
using std::left;
using std::vector;
using std::cout;
using std::endl;
using std::cin;
using std::string;


///////////////////////////////////////////////////////////////
// Extern Variables
///////////////////////////////////////////////////////////////

extern iglViewer viewer;
extern igl::opengl::glfw::imgui::ImGuiMenu menu;

extern bool visibleAxes;
extern bool visibleGround;

extern bool visibleObjModel;


extern libigl_Render myRender;

// to show tips hovering on the UI items
static void HelpMarker(const char* desc);

// non-sequential assembly related 
// Note, consider adjust resetStatus function when adding new features
extern ProgramMode program_mode;

// xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
// NOTE update resetStatus and ClearAll function when adding new features
// xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx

// input
extern PartGraph partGraph;
extern PartGraph partGraphMoved;
extern int PartIdToMoveCenter;
extern int PartIdToChangeVelocity;
extern vector<int> NumKey;// for test
extern vector<vector<bool>> KeyOrientation;// for test
extern ContactModel* contactModel;
int base_surface_model_id = -1; // the base surface model id in meshList, it is the base_surface_ memeber in contact model
int global_shape_id = -1; // the global shape id in meshList
OpenPolyMesh baseSurfaceMesh;// converted from the base surface model in meshList
OpenPolyMesh globalShapeMesh;// converted from the global shape model in meshList
// Advanced geometry construction parameters, exposed only in the Experiments panel.
double thin_edge_threshold = 0.03; // Reject very thin generated pieces during contact-to-center construction.
double construction_max_offset = 0.4; // Maximum offset distance used when building part-contact geometry.
double min_contact_edge_length = 0.0; // Drop contact edges shorter than this; 0.0 disables dropping.
double crop_sphere_radius = -1.0; // Crop generated geometry by a center sphere; negative disables cropping.
// Advanced contact ranking weights, exposed only in the Experiments panel.
double weight_variance = 0.0; // Weight for contact center variance in ranked contact selection.
double weight_max_angle = 1.0; // Weight for the maximum contact-angle term in ranked contact selection.
double weight_min_distance = 1.0; // Weight for the minimum-distance term in ranked contact selection.
vector<Eigen::MatrixXd> center_decomposed_vertices;
vector<Eigen::MatrixXi> center_decomposed_faces;
// Advanced key search ranges, exposed only in the Experiments panel.
array<double, 2> junction_u_bound = { -0.0,0.0 }; // Contact-junction search bound along local u.
array<double, 2> junction_v_bound = { -0.0,0.0 }; // Contact-junction search bound along local v.
array<double, 2> junction_w_bound = { -0.0,0.0 }; // Contact-junction search bound along the surface normal.
array<double, 2> key_t_bound = { 0.001, 0.99 }; // Parametric range of the key center along the contact.
array<double, 2> key_center_offset_up_down_bound = { -0.0, 0.0 }; // Key-center vertical offset range; negative means inward/down.
array<double, 2> key_angle_bound = { -M_PI / 2.0, M_PI / 2.0 }; // Angular range for rotating the generated key contact.
double offset_distance_experiment = 0.15; // Initial key square depth below the contact plane.
double joint_length_experiment = 0.3;
int num_key = 3; // Number of key contacts sampled for each contact pair in the advanced search.
int num_seeds = 5;

// testing 
string PuzzleFolder;
extern VelocityData solution_velocity;
extern vector<shared_ptr<PolyMesh<double>>> meshList;
extern vector<Eigen::RowVector3d> meshList_color;// original color of each mesh, used for visualization
extern vector<bool> meshList_isNaiveTriangulation; // whether the mesh is naive triangulated, used for visualization
vector<string> meshDisplayNames;
vector<bool> meshShowInPanel;
extern vector<shared_ptr<PolyMesh<double>>> partMeshList;
extern vector<Eigen::RowVector3d> partMeshList_color;// original color of each part mesh, used for visualization
extern vector<shared_ptr<PolyMesh<double>>> fabricatePartList;
extern vector<bool> visibleModelList;
extern int selectedModelID;
int inscribe_ball_id = -1; // the inscribe ball id in meshList
bool using_default_inscribe_ball = false;
Eigen::Vector3d inscribe_ball_center = Eigen::Vector3d::Zero();
double inscribe_ball_radius = 0.5;
shared_ptr<PolyMesh<double>> inscribe_ball_template = nullptr;
Eigen::Vector3d inscribe_ball_template_center = Eigen::Vector3d::Zero();
double inscribe_ball_template_radius = 0.5;
shared_ptr<PolyMesh<double>> noTouchMesh = nullptr; // the no-touch mesh in the design

int fixed_part = 0;
vector<bool> atboundary;
//int deadlock_status_id = 0;
// set tolerance
// a experiment discovery: if the structure is interlocking,
// the maximum "t" (the auxiliary variables) is around tolerance * 10
// the average of the "t" is around tolerance * 5.
// it is very useful to use these number to check whether structure is interlocking or not.
double lp_tolerance = 1e-7; // LP solver feasibility tolerance used by UniqueSolutionTest.
double tolerance_t = 1e-6; // Threshold for treating contact constraint values as equation t=0 rows.
extern double tolerance_velocity;
double rank_tolerance = 1e-5; // Numerical tolerance for the rank test inside the uniqueness solver.
double tolerance_equal = 1e-7; // Equality tolerance for UniqueTest bookkeeping, not the LP solve.

int target_motion_status_id = 0;
int dimension = 3;

//animation
extern int AnimateSpeed;
//extern bool is_restart;
extern int frame;
extern bool reverse_animation;

extern CapturePlugin captureScreen;

// experiment
extern int modelID;
extern vector<MatrixXd> modelColors;

///=========================================================================================///
///                                      Helper Functions
///=========================================================================================///

static void HelpMarker(const char* desc)
{
    if (ImGui::IsItemHovered())
    {
        ImGui::BeginTooltip();
        ImGui::PushTextWrapPos(ImGui::GetFontSize() * 35.0f);
        ImGui::TextUnformatted(desc);
        ImGui::PopTextWrapPos();
        ImGui::EndTooltip();
    }
}

string DefaultMeshDisplayName(int _mesh_id)
{
    return string("Mesh") + std::to_string(_mesh_id);
}

bool IsValidMeshId(int _mesh_id)
{
    return _mesh_id >= 0 && _mesh_id < meshList.size();
}

void EnsureMeshPanelMetadata()
{
    const size_t mesh_count = meshList.size();
    const size_t old_name_count = meshDisplayNames.size();

    if (meshDisplayNames.size() < mesh_count)
    {
        meshDisplayNames.reserve(mesh_count);
        for (size_t i = old_name_count; i < mesh_count; ++i)
        {
            meshDisplayNames.push_back(DefaultMeshDisplayName(static_cast<int>(i)));
        }
    }
    else if (meshDisplayNames.size() > mesh_count)
    {
        meshDisplayNames.resize(mesh_count);
    }

    if (meshShowInPanel.size() < mesh_count)
    {
        meshShowInPanel.resize(mesh_count, true);
    }
    else if (meshShowInPanel.size() > mesh_count)
    {
        meshShowInPanel.resize(mesh_count);
    }
}

void SetMeshPanelItem(int _mesh_id, const string& _name, bool _show_in_panel = true)
{
    EnsureMeshPanelMetadata();
    if (!IsValidMeshId(_mesh_id))
        return;

    meshDisplayNames[_mesh_id] = _name;
    meshShowInPanel[_mesh_id] = _show_in_panel;
}

void ApplyInputMeshDisplayNames()
{
    EnsureMeshPanelMetadata();

    if (IsValidMeshId(global_shape_id))
        SetMeshPanelItem(global_shape_id, "Global Shape", true);

    if (IsValidMeshId(base_surface_model_id) && base_surface_model_id != global_shape_id)
        SetMeshPanelItem(base_surface_model_id, "Reference Sphere", true);

    if (IsValidMeshId(inscribe_ball_id) && inscribe_ball_id != global_shape_id)
        SetMeshPanelItem(inscribe_ball_id, "Reference Sphere", true);

    for (int iMesh = 0; iMesh < meshList.size(); ++iMesh)
    {
        if (meshList[iMesh] == noTouchMesh)
            SetMeshPanelItem(iMesh, "No Touch Region", false);
    }
}

vector<string> MakePartDisplayNames(int _part_count)
{
    vector<string> names;
    names.reserve(std::max(0, _part_count));
    for (int iPart = 0; iPart < _part_count; ++iPart)
    {
        names.push_back(string("part") + std::to_string(iPart));
    }
    return names;
}

std::filesystem::path DefaultInscribeBallPath()
{
    const std::filesystem::path data_path{ std::string(UNITTEST_DATAPATH) };
    if (!data_path.empty())
        return data_path / "inscribe.obj";

    const std::filesystem::path current_path = std::filesystem::current_path();
    const vector<std::filesystem::path> candidates = {
        current_path / "data" / "inscribe.obj",
        current_path.parent_path() / "data" / "inscribe.obj",
        current_path.parent_path().parent_path() / "data" / "inscribe.obj"
    };
    for (const auto& candidate : candidates)
    {
        if (std::filesystem::exists(candidate))
            return candidate;
    }
    return current_path / "data" / "inscribe.obj";
}

double MeshBoundingRadius(const shared_ptr<PolyMesh<double>>& _mesh)
{
    if (_mesh == nullptr || _mesh->vertexList.empty())
        return 0.5;

    auto bbox = _mesh->bbox();
    double radius = 0.5 * std::max(bbox.size[0], std::max(bbox.size[1], bbox.size[2]));
    if (radius <= 1e-6)
        radius = 0.5;
    return radius;
}

bool SetInscribeBallTemplate(const shared_ptr<PolyMesh<double>>& _mesh)
{
    if (_mesh == nullptr || _mesh->vertexList.empty())
        return false;

    inscribe_ball_template = make_shared<PolyMesh<double>>(*_mesh);
    auto bbox = _mesh->bbox();
    inscribe_ball_template_center = bbox.cenPt;
    inscribe_ball_template_radius = MeshBoundingRadius(_mesh);
    return true;
}

shared_ptr<PolyMesh<double>> BuildInscribeBallMeshFromTemplate()
{
    if (inscribe_ball_template == nullptr || inscribe_ball_template->vertexList.empty())
        return nullptr;

    inscribe_ball_radius = std::max(inscribe_ball_radius, 1e-6);
    const double template_radius = std::max(inscribe_ball_template_radius, 1e-6);
    const double scale = inscribe_ball_radius / template_radius;

    shared_ptr<PolyMesh<double>> ball = make_shared<PolyMesh<double>>(*inscribe_ball_template);
    for (auto& vertex : ball->vertexList)
    {
        vertex->pos = inscribe_ball_center + (vertex->pos - inscribe_ball_template_center) * scale;
    }
    return ball;
}

shared_ptr<PolyMesh<double>> ReadDefaultInscribeBallMesh()
{
    const std::filesystem::path default_path = DefaultInscribeBallPath();
    if (!std::filesystem::exists(default_path))
    {
        cout << "WARNING: default inscribe ball not found: " << default_path.string() << endl;
        return nullptr;
    }

    shared_ptr<PolyMesh<double>> polyMesh = make_shared<PolyMesh<double>>();
    if (!polyMesh->readOBJModel(default_path.string().c_str(), false) || polyMesh->vertexList.empty())
    {
        cout << "WARNING: failed to read default inscribe ball: " << default_path.string() << endl;
        return nullptr;
    }

    cout << "NOTE: loaded default inscribe ball from " << default_path.string() << endl;
    return polyMesh;
}

bool ComputeDefaultInscribeBall(Eigen::Vector3d& _center, double& _radius)
{
    bool found_vertex = false;
    Eigen::Vector3d min_pt = Eigen::Vector3d::Zero();
    Eigen::Vector3d max_pt = Eigen::Vector3d::Zero();

    for (int iMesh = 0; iMesh < meshList.size(); ++iMesh)
    {
        if (iMesh == inscribe_ball_id)
            continue;
        const auto& mesh = meshList[iMesh];
        if (mesh == nullptr || mesh == noTouchMesh)
            continue;
        for (const auto& vertex : mesh->vertexList)
        {
            if (!found_vertex)
            {
                min_pt = vertex->pos;
                max_pt = vertex->pos;
                found_vertex = true;
            }
            else
            {
                min_pt = min_pt.cwiseMin(vertex->pos);
                max_pt = max_pt.cwiseMax(vertex->pos);
            }
        }
    }

    if (!found_vertex)
        return false;

    const Eigen::Vector3d size = max_pt - min_pt;
    _center = 0.5 * (min_pt + max_pt);
    _radius = 0.45 * std::min(size[0], std::min(size[1], size[2]));
    if (_radius <= 1e-6)
        _radius = 0.5 * std::max(size[0], std::max(size[1], size[2]));
    if (_radius <= 1e-6)
        _radius = 0.5;
    return true;
}

void SyncInscribeBallControlsFromMesh()
{
    if (inscribe_ball_id < 0 || inscribe_ball_id >= meshList.size() || meshList[inscribe_ball_id] == nullptr ||
        meshList[inscribe_ball_id]->vertexList.empty())
    {
        return;
    }

    if (!SetInscribeBallTemplate(meshList[inscribe_ball_id]))
        return;

    inscribe_ball_center = inscribe_ball_template_center;
    inscribe_ball_radius = inscribe_ball_template_radius;
}

void RedrawMeshesPreserveState(bool _update_camera)
{
    meshList_color.clear();
    myRender.ClearViewer(viewer);
    EnsureMeshPanelMetadata();

    if (meshList_isNaiveTriangulation.size() != meshList.size())
        meshList_isNaiveTriangulation.resize(meshList.size(), false);
    if (visibleModelList.size() != meshList.size())
        visibleModelList.resize(meshList.size(), true);

    for (int iMesh = 0; iMesh < meshList.size(); ++iMesh)
    {
        Eigen::RowVector3d color = myRender.DrawObjModel(
            viewer, *meshList[iMesh], meshList_isNaiveTriangulation[iMesh], nullptr, visibleModelList[iMesh]);
        meshList_color.push_back(color);
    }
    partMeshList = meshList;
    partMeshList_color = meshList_color;
    if (_update_camera)
        myRender.UpdateCamera(viewer);
    if (partGraph.GetPartNum() > 0)
        myRender.DrawPartGraphOverlay(viewer, 0, partGraph);
}

void ApplyInscribeBallControls()
{
    if (inscribe_ball_id < 0 || inscribe_ball_id >= meshList.size())
        return;

    shared_ptr<PolyMesh<double>> updated_ball = BuildInscribeBallMeshFromTemplate();
    if (updated_ball == nullptr)
        return;

    meshList[inscribe_ball_id] = updated_ball;
    base_surface_model_id = inscribe_ball_id;
    if (global_shape_id < 0 && meshList.size() > 1)
        global_shape_id = 1;
    RedrawMeshesPreserveState(false);
}

void addMesh(const vector<shared_ptr<PolyMesh<double>>>& _mesh, bool _naive_triangulation = false,
    vector<Eigen::RowVector3d>* _color = nullptr, bool _is_visible = true,
    vector<string>* _display_names = nullptr, bool _show_in_panel = true)
{
    const int first_mesh_id = static_cast<int>(meshList.size());
    meshList.insert(meshList.end(), _mesh.begin(), _mesh.end());
	meshList_isNaiveTriangulation.insert(meshList_isNaiveTriangulation.end(), _mesh.size(), _naive_triangulation);
    visibleModelList.resize(meshList.size(), _is_visible);
    EnsureMeshPanelMetadata();
    for (int iMesh = 0; iMesh < _mesh.size(); ++iMesh)
    {
        const int mesh_id = first_mesh_id + iMesh;
        if (_display_names != nullptr && iMesh < _display_names->size())
            SetMeshPanelItem(mesh_id, (*_display_names)[iMesh], _show_in_panel);
        else
            meshShowInPanel[mesh_id] = _show_in_panel;
    }

    //meshList_color.clear();
    //myRender.ClearViewer(viewer);
	int counter = 0;
    for (const auto& iMesh : _mesh)
    {
        Eigen::RowVector3d color;
        if (_color == nullptr)
        {
            color = myRender.DrawObjModel(viewer, *iMesh, _naive_triangulation, nullptr, _is_visible);
        }
        else
        {
            color = myRender.DrawObjModel(viewer, *iMesh, _naive_triangulation, &(*_color)[counter], _is_visible);
        }
		counter++;
		meshList_color.push_back(color);
    }
    myRender.UpdateCamera(viewer);
}

void FindFaceMap_Meshlist2Viewer(const shared_ptr<PolyMesh<double>>& _mesh, int _viewer_model_id,
    vector<vector<int>>& _face_map_meshlist2viewer)
{
	// if _mesh polygons are all triangles, then the face id in the meshList is the same as the face id in the viewer, do not need to find the mapping
    bool is_all_triangles = true;
    for (const auto& poly : _mesh->polyList)
    {
        if (poly->getVertices().size() != 3)
        {
            is_all_triangles = false;
            break;
        }
	}
    if (is_all_triangles)
    {
        _face_map_meshlist2viewer.clear();
        _face_map_meshlist2viewer.resize(_mesh->polyList.size());
        for (int FaceId = 0; FaceId < _mesh->polyList.size(); FaceId++)
        {
            _face_map_meshlist2viewer[FaceId].push_back(FaceId);
        }
        return;
    }

    // find the corresponding face id in the meshList
    _face_map_meshlist2viewer.clear();
    _face_map_meshlist2viewer.resize(_mesh->polyList.size());
    for (int FaceId = 0; FaceId < _mesh->polyList.size(); FaceId++)
    {
        const MatrixXi& F = viewer.data_list[myRender.groundMeshNum + myRender.axesMeshNum + 1 + _viewer_model_id].F;

        for (int iViewerFace = 0; iViewerFace < F.rows(); ++iViewerFace)
        {
			_Polygon<double> viewerFace;
			vector<Vector3d> polyJ;
			myRender.GetVertices(viewer, iViewerFace, polyJ);
			viewerFace.setVertices(polyJ);
			if (IsPolygonIntersection(*_mesh->polyList[FaceId], viewerFace))
			{
				_face_map_meshlist2viewer[FaceId].push_back(iViewerFace);
			}

        }
    }
}

void ValidateTargetMotion(const vector<shared_ptr<PolyMesh<double>>>& _partMeshList,
	vector<bool>& _atboundary, const PartGraph& _partGraph,
    Eigen::VectorXd& _packed_solution_velocity,
    int& _target_motion_status_id, bool _render = true, bool _log_info = true)
{
    _atboundary.assign(_partMeshList.size(), false);
    if (fixed_part >= 0 && fixed_part < _atboundary.size())
    {
        _atboundary[fixed_part] = true;
    }
    else
    {
        _atboundary[0] = true;
    }

    Eigen::VectorXd& packed_solution_velocity = _packed_solution_velocity;
    shared_ptr<ContactGraph<double>> contact_graph;
    // construct the contact graph
    contact_graph = make_shared<ContactGraph<double>>();
    contact_graph->buildFromMeshes(_partMeshList, _atboundary, 1e-3);

    // find the packed solution velocity
    const std::vector<Eigen::Vector3d>& part_velocity = *_partGraph.GetPartVelocityPointer();
    packed_solution_velocity.setZero(contact_graph->dynamic_nodes.size() * 6);
    for (weak_ptr<ContactGraphNode<double>> DynamicNode : contact_graph->dynamic_nodes)
    {
        packed_solution_velocity[DynamicNode.lock()->dynamicID * 6] = part_velocity[DynamicNode.lock()->staticID][0] - part_velocity[fixed_part][0];
        packed_solution_velocity[DynamicNode.lock()->dynamicID * 6 + 1] = part_velocity[DynamicNode.lock()->staticID][1] - part_velocity[fixed_part][1];
        packed_solution_velocity[DynamicNode.lock()->dynamicID * 6 + 2] = part_velocity[DynamicNode.lock()->staticID][2] - part_velocity[fixed_part][2];
        packed_solution_velocity[DynamicNode.lock()->dynamicID * 6 + 3] = 0.0;
        packed_solution_velocity[DynamicNode.lock()->dynamicID * 6 + 4] = 0.0;
        packed_solution_velocity[DynamicNode.lock()->dynamicID * 6 + 5] = 0.0;

        if (DynamicNode.lock()->staticID == fixed_part)
        {
            cout << "!!!!!!!!!!ERROR!!!!!!!!!!!!!!! error, fixed part is dynamic" << endl;
            assert(false);
        }

        //print the packed solution velocity
        if (_log_info)
        {
            cout << "part " << DynamicNode.lock()->staticID << " velocity: "
                << packed_solution_velocity[DynamicNode.lock()->dynamicID * 6] << " "
                << packed_solution_velocity[DynamicNode.lock()->dynamicID * 6 + 1] << " "
                << packed_solution_velocity[DynamicNode.lock()->dynamicID * 6 + 2] << " " << endl;
        }
    }

    RenderElements* render = nullptr;
    RenderElements render_elementssssssssss;
    if (_render)
    {
        render = &render_elementssssssssss;
	}

    bool is_2D = false; //currently only support 3D version
    bool is_translation_only = false;// currently only support translation + rotation version
    UniqueSolutionTest unique_solution_test(packed_solution_velocity, contact_graph, is_2D, tolerance_equal, is_translation_only);
    double value_linear_program = 0.0;
    // output -1 if the tested velocity is not a solution
    //         0 if the solution is not unique
    // 		   1 if the solution is unique, the value is the value of the linear program
    int unique_id = unique_solution_test.LinearProgramValue(lp_tolerance, tolerance_t, rank_tolerance, value_linear_program, nullptr, _log_info, false, render);


    if (unique_id == -1)
    {
        _target_motion_status_id = 1; // not a solution
    }
    else if (unique_id == 0)
    {
        _target_motion_status_id = 3; // non-unique
    }
    else if (unique_id == 1)
    {
        _target_motion_status_id = 2; // unique
    }
}

void AfterReadModel(bool _naive_triangulation = false, bool _scale_mesh = false)
{
    //std::cout << CGAL_VERSION << std::endl;

    // translate meshes bounding box center to origin for better track ball visualization
    //MoveToCenter(meshList);

    if (_scale_mesh)
    {
        ScaleMesh(meshList, 1.0);// scale, such that the max edge length of the bounding box is input size
    }

    partMeshList = meshList;

    //atboundary.resize(meshList.size(), false);
    //if (fixed_part >= 0 && fixed_part < meshList.size())
    //{
    //    atboundary[fixed_part] = true;
    //}
    //else
    //{
    //    atboundary[0] = true;
    //}

	meshList_isNaiveTriangulation.resize(meshList.size(), _naive_triangulation);
    EnsureMeshPanelMetadata();
    ApplyInputMeshDisplayNames();

    meshList_color.clear();
    myRender.ClearViewer(viewer);
    for (const auto& iMesh : meshList)
    {
        Eigen::RowVector3d color = myRender.DrawObjModel(viewer, *iMesh, _naive_triangulation);
        meshList_color.push_back(color);
    }
    myRender.UpdateCamera(viewer);
    //myRender.SetCamera(viewer, 0.1, Vector3f(-10, 10, 10));
	partMeshList_color = meshList_color;

    resetStatus();
}

void ClearAll()
{
    resetStatus();

	meshList.clear();
    meshList_color.clear();
	meshList_isNaiveTriangulation.clear();
    meshDisplayNames.clear();
    meshShowInPanel.clear();
	partMeshList.clear();
	partMeshList_color.clear();
	visibleModelList.clear();
	inscribe_ball_id = -1;
	using_default_inscribe_ball = false;
	inscribe_ball_center = Eigen::Vector3d::Zero();
	inscribe_ball_radius = 0.5;
	inscribe_ball_template = nullptr;
	inscribe_ball_template_center = Eigen::Vector3d::Zero();
	inscribe_ball_template_radius = 0.5;
	noTouchMesh = nullptr;
    if (contactModel != nullptr)
    {
        delete contactModel;
		contactModel = nullptr;
    }
	base_surface_model_id = -1;
	global_shape_id = -1;
    baseSurfaceMesh.clear();
	globalShapeMesh.clear();
    center_decomposed_vertices.clear();
    center_decomposed_faces.clear();

	program_mode = ProgramMode::Empty;
}

// notice that this also modify the partGraph topology
void ComputeSpacePartition(OpenPolyMesh& _open_poly_mesh, int _model_id, vector<FaceCluster::ClusterInfo>& _face_clusters_distributed,
    RenderElements& _render_elements,
    vector<pair<RenderElements, int>>& _render_elements_other_mesh,
    MatrixXd& C, MatrixXd& C2, MatrixXd& C3,
    const vector<Eigen::RowVector3d>& _colors,
    const Eigen::Vector3d& _plane_center)
{
    cout << "Compute Space Partitioning" << endl;

    // input:
    // 1. part graph for velocity and part number
    // 2. open_poly_mesh for the base mesh
    // 3. center of the planes (default is origin)
    // 4. todo: allow plane normal to tilt

    int num_part = partGraph.GetPartNum();
    assert(partGraph.GetPartVelocityPointer()->size() == num_part);
    SpacePartition space_partition(_open_poly_mesh, num_part, *partGraph.GetPartVelocityPointer());
    const Eigen::Vector3d& plane_center = _plane_center; // default center is origin
    space_partition.ComputePartitioning_DefaultNormal(plane_center);
    vector<vector<int>> face_in_space_ids;
    space_partition.GetFacesInSpaceIDs(face_in_space_ids);
    vector<vector<int>> face_map_meshlist2viewer;
    const int& model_id = _model_id;
    auto timeFindFaceMap_Meshlist2Viewer_start = std::chrono::high_resolution_clock::now();

    FindFaceMap_Meshlist2Viewer(meshList[model_id], model_id, face_map_meshlist2viewer);

    auto timeFindFaceMap_Meshlist2Viewer_end = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> elapsed_FindFaceMap_Meshlist2Viewer = timeFindFaceMap_Meshlist2Viewer_end - timeFindFaceMap_Meshlist2Viewer_start;
    cout << "Finding face map from meshlist to viewer time: " << elapsed_FindFaceMap_Meshlist2Viewer.count() << " seconds" << endl;

    // paint faces
	const vector<Eigen::RowVector3d>& colors = _colors;

    // -----------------------------------------------------------
    // experiment color 1
    // -----------------------------------------------------------
    //set mesh color white and change selected faces color
    C.resize(viewer.data_list[myRender.groundMeshNum + myRender.axesMeshNum + 1 + model_id].F.rows(), 3);
    for (int i = 0; i < viewer.data_list[myRender.groundMeshNum + myRender.axesMeshNum + 1 + model_id].F.rows(); ++i)
    {
        C(i, 0) = 1.0;
        C(i, 1) = 1.0;
        C(i, 2) = 1.0;
    }
    assert(face_in_space_ids.size() == meshList[model_id]->polyList.size());
    for (int iFaceMeshlist = 0; iFaceMeshlist < face_in_space_ids.size(); ++iFaceMeshlist)
    {
        // one face in the meshList may be triangulated to multiple faces in the viewer
        for (int FaceViewer = 0; FaceViewer < face_map_meshlist2viewer[iFaceMeshlist].size(); ++FaceViewer)
        {
            int face_id = face_map_meshlist2viewer[iFaceMeshlist][FaceViewer];
            assert(face_id >= 0 && face_id < C.rows());
            if (face_in_space_ids[iFaceMeshlist].size() == 1)
            {
                C.row(face_id) = colors[face_in_space_ids[iFaceMeshlist][0]];
            }
            else
            {
                // if the face is in multiple spaces, average the colors
                // and make the color pale a bit to differentiate from the original color
                Eigen::RowVector3d average_color = Eigen::RowVector3d::Zero();
                for (int iPart = 0; iPart < face_in_space_ids[iFaceMeshlist].size(); iPart++)
                {
                    average_color += colors[face_in_space_ids[iFaceMeshlist][iPart]];
                }
                average_color /= face_in_space_ids[iFaceMeshlist].size();
                // make the color pale
                average_color = average_color * 0.8 + Eigen::RowVector3d(0.8, 0.8, 0.8) * 0.2;
                //C.row(face_id) = average_color;
                C.row(face_id) = Eigen::RowVector3d(0.8, 0.8, 0.8);

            }
        }
    }

    // -----------------------------------------------------------
    // experiment color 2
    // assign different color for disconnected faces of parts
    // -----------------------------------------------------------
    C2.resize(viewer.data_list[myRender.groundMeshNum + myRender.axesMeshNum + 1 + model_id].F.rows(), 3);
    auto timeface_cluster_start = std::chrono::high_resolution_clock::now();

    FaceCluster face_cluster(face_in_space_ids, _open_poly_mesh);
    face_cluster.FindClusters();
    auto timeface_cluster_end = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> elapsed_face_cluster = timeface_cluster_end - timeface_cluster_start;
    cout << "face clustering time: " << elapsed_face_cluster.count() << " seconds" << endl;

    const vector<FaceCluster::ClusterInfo>& face_clusters = *face_cluster.GetClusters();
    for (int i = 0; i < viewer.data_list[myRender.groundMeshNum + myRender.axesMeshNum + 1 + model_id].F.rows(); ++i)
    {
        C2.row(i) = Eigen::RowVector3d(1.0, 1.0, 1.0);
    }
    for (int iCluster = 0; iCluster < face_clusters.size(); ++iCluster)
    {
        const FaceCluster::ClusterInfo& cluster = face_clusters[iCluster];
        if (cluster.space_ids_.size() == 1)
        {
            // if the cluster is in one space, use the color of the space
            int space_id = cluster.space_ids_[0];
            int region_num = cluster.face_ids_.size();
            for (int iRegion = 0; iRegion < region_num; ++iRegion)
            {
                vector<int> face_id = cluster.face_ids_[iRegion];
                for (int iFace = 0; iFace < face_id.size(); ++iFace)
                {
                    vector<int> face_viewer_id = face_map_meshlist2viewer[face_id[iFace]];
                    for (int iFaceViewer = 0; iFaceViewer < face_viewer_id.size(); ++iFaceViewer)
                    {
                        int face_id_viewer = face_viewer_id[iFaceViewer];
                        assert(face_id_viewer >= 0 && face_id_viewer < C2.rows());

                        // modifiy the intensity of the color for different regions
                        double ratio = iRegion / double(region_num);
                        //ratio /= 2.0; // make the color less pale
                        C2.row(face_id_viewer) = colors[space_id] * (1.0 - ratio) + Eigen::RowVector3d(0.8, 0.8, 0.8) * ratio;

                        //// use same color for all regions
                        //C2.row(face_id_viewer) = colors[space_id];
                    }
                }
            }
        }
        else
        {
            // if the face is in multiple spaces, average the colors
            // and make the color pale a bit to differentiate from the original color
            Eigen::RowVector3d average_color = Eigen::RowVector3d::Zero();
            for (int iPart = 0; iPart < cluster.space_ids_.size(); iPart++)
            {
                average_color += colors[cluster.space_ids_[iPart]];
            }
            average_color /= cluster.space_ids_.size();
            // make the color pale
            average_color = average_color * 0.8 + Eigen::RowVector3d(0.8, 0.8, 0.8) * 0.2;
            for (int iRegion = 0; iRegion < cluster.face_ids_.size(); ++iRegion)
            {
                vector<int> face_id = cluster.face_ids_[iRegion];
                for (int iFace = 0; iFace < face_id.size(); ++iFace)
                {
                    vector<int> face_viewer_id = face_map_meshlist2viewer[face_id[iFace]];
                    for (int iFaceViewer = 0; iFaceViewer < face_viewer_id.size(); ++iFaceViewer)
                    {
                        int face_id_viewer = face_viewer_id[iFaceViewer];
                        assert(face_id_viewer >= 0 && face_id_viewer < C2.rows());
                        C2.row(face_id_viewer) = average_color;
                    }
                }
            }
        }

    }

    // -----------------------------------------------------------
    // distribute uncertain faces that belongs to multiple spaces
    // compute areas of faces and the clusters, give uncertain face to smaller cluster first
    // 1. get space adjacency(part graph topology)
    // 2. from the smallest cluster, give it the uncertain faces of its largest cluster neighbor
    // 3. update cluster areas, repeat 2. until all uncertain faces are assigned
    // 4. check connectivity(then think what to do next)
    // 5. update part graph topology after dealing with connectivity
    // -----------------------------------------------------------

    // compute area of each face
    vector<double> face_areas(meshList[model_id]->polyList.size(), 0.0);
    for (int iFace = 0; iFace < meshList[model_id]->polyList.size(); ++iFace)
    {
        const auto poly = meshList[model_id]->polyList[iFace];
        face_areas[iFace] = poly->area();
    }
    RenderElements& render_elements = _render_elements;
    vector<pair<RenderElements, int>>& render_elements_other_mesh = _render_elements_other_mesh;// (overlay, and mesh id)

    auto timedistribute_start = std::chrono::high_resolution_clock::now();

    DistributeUncertainFace distribute(_open_poly_mesh, face_areas, face_clusters, num_part);
    distribute.Distribute(plane_center, *partGraph.GetPartVelocityPointer(), render_elements);

    auto timedistribute_end = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> elapsed_distribute = timedistribute_end - timedistribute_start;
    cout << "distributing uncertain faces time: " << elapsed_distribute.count() << " seconds" << endl;

    vector<FaceCluster::ClusterInfo>& face_clusters_distributed = _face_clusters_distributed;
    face_clusters_distributed = *distribute.GetClusters();
    for (int iCluster = 0; iCluster < face_clusters_distributed.size(); ++iCluster)
    {
        const FaceCluster::ClusterInfo& cluster = face_clusters_distributed[iCluster];
        assert(cluster.space_ids_.size() == 1);
        assert(cluster.face_ids_.size() == 1);
    }

    C3.resize(viewer.data_list[myRender.groundMeshNum + myRender.axesMeshNum + 1 + model_id].F.rows(), 3);
    for (int i = 0; i < viewer.data_list[myRender.groundMeshNum + myRender.axesMeshNum + 1 + model_id].F.rows(); ++i)
    {
        C3.row(i) = Eigen::RowVector3d(1.0, 1.0, 1.0);
    }
    for (int iCluster = 0; iCluster < face_clusters_distributed.size(); ++iCluster)
    {
        const FaceCluster::ClusterInfo& cluster = face_clusters_distributed[iCluster];
        if (cluster.space_ids_.size() == 1)
        {
            // if the cluster is in one space, use the color of the space
            int space_id = cluster.space_ids_[0];
            int region_num = cluster.face_ids_.size();
            for (int iRegion = 0; iRegion < region_num; ++iRegion)
            {
                vector<int> face_id = cluster.face_ids_[iRegion];
                for (int iFace = 0; iFace < face_id.size(); ++iFace)
                {
                    vector<int> face_viewer_id = face_map_meshlist2viewer[face_id[iFace]];
                    for (int iFaceViewer = 0; iFaceViewer < face_viewer_id.size(); ++iFaceViewer)
                    {
                        int face_id_viewer = face_viewer_id[iFaceViewer];
                        assert(face_id_viewer >= 0 && face_id_viewer < C3.rows());

                        //// modifiy the intensity of the color for different regions
                        //double ratio = iRegion / double(region_num);
                        ////ratio /= 2.0; // make the color less pale
                        //C2.row(face_id_viewer) = colors[space_id] * (1.0 - ratio) + Eigen::RowVector3d(0.8, 0.8, 0.8) * ratio;

                        // use same color for all regions

                        if (iRegion > 0)
                        {
                            double ratio = 0.5;
                            C3.row(face_id_viewer) = colors[space_id] * (1.0 - ratio) + Eigen::RowVector3d(0.8, 0.8, 0.8) * ratio;

                        }
                        else
                        {
                            int debug_color = 1;
                            C3.row(face_id_viewer) = colors[space_id];
                            //C3.row(face_id_viewer) = colors[debug_color];
                        }
                    }
                }
            }
        }
        else
        {
            // this case should not happen, because we already distributed uncertain faces
        }
    }

    // ---------------------------------------------------------------------------------
    // determine the part graph topology after distributing uncertain faces
    //---------------------------------------------------------------------------------
    // part graph topology
    for (int iCluster = 0; iCluster < face_clusters_distributed.size(); ++iCluster)
    {

        vector<int> neighbor_clusters_;
        distribute.FindNeighborInfo_SingleFaceGroup(iCluster, face_clusters_distributed, neighbor_clusters_);
        const FaceCluster::ClusterInfo& cluster = face_clusters_distributed[iCluster];

        for (int iNeighbor = 0; iNeighbor < neighbor_clusters_.size(); ++iNeighbor)
        {
            int neighbor_id = neighbor_clusters_[iNeighbor];
            const FaceCluster::ClusterInfo& neighbor_cluster = face_clusters_distributed[neighbor_id];
            if (neighbor_cluster.space_ids_.size() == 1 && cluster.space_ids_.size() == 1)
            {
                // add edge between the two spaces
                int space_id1 = cluster.space_ids_[0];
                int space_id2 = neighbor_cluster.space_ids_[0];
                int exist_id = partGraph.AddEdge(space_id1, space_id2);// this will not create a new edge if it already exists
            }
        }
    }

    // ---------------------------------------------------------------------------------
    // corefine base mesh and space partition again
    // ---------------------------------------------------------------------------------
    cout << "Corefining base mesh and space partition" << endl;
    BaseCorefine base_corefine(&partGraph, _open_poly_mesh);
    base_corefine.Corfine_DefaultNormal(plane_center);
    // visualize corefine result, convert to PolyMesh and add to meshList
    shared_ptr<PolyMesh<double>> corefine_PolyMesh = make_shared<PolyMesh<double>>();
    ConvertOpenMeshToPolyMesh(_open_poly_mesh, *corefine_PolyMesh);
    addMesh(vector<shared_ptr<PolyMesh<double>>>{corefine_PolyMesh}, true, nullptr, false, nullptr, false);

    // go through the whole process again

    cout << "Re-Compute Space Partitioning" << endl;

    SpacePartition space_partition2(_open_poly_mesh, num_part, *partGraph.GetPartVelocityPointer());
    space_partition2.ComputePartitioning_DefaultNormal(plane_center, true, &render_elements);

    vector<vector<int>> face_in_space_ids2;
    space_partition2.GetFacesInSpaceIDs(face_in_space_ids2);
    vector<vector<int>> face_map_meshlist2viewer2;
    //FindFaceMap_Meshlist2Viewer(meshList.back(), meshList.size() - 1, face_map_meshlist2viewer2);
    // try simply construct face_map_meshlist2viewer2 as the trivial map
    for (int iFace = 0; iFace < meshList.back()->polyList.size(); ++iFace)
    {
        vector<int> face_viewer_id{ iFace };

        face_map_meshlist2viewer2.push_back(face_viewer_id);
    }

    // -----------------------------------------------------------
    // experiment color 1
    // -----------------------------------------------------------
    //set mesh color white and change selected faces color
    if (0) {
        render_elements_other_mesh.push_back(std::make_pair(RenderElements(), meshList.size() - 1));
        MatrixXd C_co0(viewer.data_list[myRender.groundMeshNum + myRender.axesMeshNum + meshList.size()].F.rows(), 3);
        for (int i = 0; i < viewer.data_list[myRender.groundMeshNum + myRender.axesMeshNum + meshList.size()].F.rows(); ++i)
        {
            C_co0(i, 0) = 1.0;
            C_co0(i, 1) = 0.0;
            C_co0(i, 2) = 0.0;
        }
        assert(face_in_space_ids2.size() == meshList.back()->polyList.size());
        vector<int> fac_size1;
        for (int iFaceMeshlist = 0; iFaceMeshlist < face_in_space_ids2.size(); ++iFaceMeshlist)
        {
            // one face in the meshList may be triangulated to multiple faces in the viewer
            for (int FaceViewer = 0; FaceViewer < face_map_meshlist2viewer2[iFaceMeshlist].size(); ++FaceViewer)
            {
                int face_id = face_map_meshlist2viewer2[iFaceMeshlist][FaceViewer];
                assert(face_id >= 0 && face_id < C_co0.rows());
                if (face_in_space_ids2[iFaceMeshlist].size() == 1)
                {
                    //C_co0.row(face_id) = Eigen::RowVector3d(0.0,0.0,1.0);
//                                if (face_in_space_ids2[iFaceMeshlist][0] == 0)
//                                {
                                    //////visualize a point at the center of the face
                                    ////Eigen::Vector3d face_center = meshList.back()->polyList[iFaceMeshlist]->center();
////                                    render_elements_other_mesh.back().first.AddPoint(face_center, colors[face_in_space_ids2[iFaceMeshlist][0]]);

//                                }
                    C_co0.row(face_id) = colors[face_in_space_ids2[iFaceMeshlist][0]];

                    fac_size1.push_back(face_id);
                }
                else
                {
                    // if the face is in multiple spaces, average the colors
                    // and make the color pale a bit to differentiate from the original color
                    Eigen::RowVector3d average_color = Eigen::RowVector3d::Zero();
                    for (int iPart = 0; iPart < face_in_space_ids2[iFaceMeshlist].size(); iPart++)
                    {
                        average_color += colors[face_in_space_ids2[iFaceMeshlist][iPart]];
                    }
                    average_color /= face_in_space_ids2[iFaceMeshlist].size();
                    // make the color pale
                    average_color = average_color * 0.8 + Eigen::RowVector3d(0.8, 0.8, 0.8) * 0.2;
                    //C.row(face_id) = average_color;
                    C_co0.row(face_id) = Eigen::RowVector3d(0.8, 0.8, 0.8);

                }
            }
        }
        viewer.data_list[myRender.groundMeshNum + myRender.axesMeshNum + meshList.size()].set_colors(C_co0);

        // debug, check wheter fac_size1 includes all viewer faces
        if (1)
        {
            std::sort(fac_size1.begin(), fac_size1.end());
            auto last = std::unique(fac_size1.begin(), fac_size1.end());
            fac_size1.erase(last, fac_size1.end());
            if (fac_size1.size() != C_co0.rows())
            {
                cout << "BAD: fac_size1 size " << fac_size1.size() << " != C_co0.rows() " << C_co0.rows() << endl;
            }
            else
            {
                cout << "GOOD: fac_size1 size " << fac_size1.size() << " == C_co0.rows() " << C_co0.rows() << endl;
            }

        }
    }

    FaceCluster face_cluster2(face_in_space_ids2, _open_poly_mesh);
    cout << "Finding Clusters ..." << endl;
    face_cluster2.FindClusters();
    const vector<FaceCluster::ClusterInfo>& face_clusters2 = *face_cluster2.GetClusters();
    vector<double> face_areas2(meshList.back()->polyList.size(), 0.0);
    for (int iFace = 0; iFace < meshList.back()->polyList.size(); ++iFace)
    {
        const auto poly = meshList.back()->polyList[iFace];
        face_areas2[iFace] = poly->area();
    }
    cout << "Distributing Uncertain Faces ..." << endl;
    DistributeUncertainFace distribute2(_open_poly_mesh, face_areas2, face_clusters2, num_part);

    distribute2.Distribute(plane_center, *partGraph.GetPartVelocityPointer(), render_elements);
    face_clusters_distributed = *distribute2.GetClusters();// update the distributed clusters
    cout << "Distributing Uncertain Faces Finished" << endl;
    // color the corefined mesh with distributed clusters
    if (1)
    {
        vector<int> spaces;
        vector<int> space_appearance_count(num_part, 0);
        MatrixXd C_co(viewer.data_list[myRender.groundMeshNum + myRender.axesMeshNum + meshList.size()].F.rows(), 3);
        for (int i = 0; i < viewer.data_list[myRender.groundMeshNum + myRender.axesMeshNum + meshList.size()].F.rows(); ++i)
        {
            C_co.row(i) = Eigen::RowVector3d(1.0, 1.0, 1.0);
        }
        for (int iCluster = 0; iCluster < face_clusters_distributed.size(); ++iCluster)
        {
            const FaceCluster::ClusterInfo& cluster = face_clusters_distributed[iCluster];
            if (cluster.space_ids_.size() == 1)
            {
                // if the cluster is in one space, use the color of the space
                int space_id = cluster.space_ids_[0];

                int region_num = cluster.face_ids_.size();
                for (int iRegion = 0; iRegion < region_num; ++iRegion)
                {
                    vector<int> face_id = cluster.face_ids_[iRegion];
                    for (int iFace = 0; iFace < face_id.size(); ++iFace)
                    {
                        vector<int> face_viewer_id = face_map_meshlist2viewer2[face_id[iFace]];
                        for (int iFaceViewer = 0; iFaceViewer < face_viewer_id.size(); ++iFaceViewer)
                        {
                            int face_id_viewer = face_viewer_id[iFaceViewer];
                            assert(face_id_viewer >= 0 && face_id_viewer < C_co.rows());

                            //// modifiy the intensity of the color for different regions
                            //double ratio = iRegion / double(region_num);
                            ////ratio /= 2.0; // make the color less pale
                            //C2.row(face_id_viewer) = colors[space_id] * (1.0 - ratio) + Eigen::RowVector3d(0.8, 0.8, 0.8) * ratio;

                            // use same color for all regions

                            if (iRegion > 0)
                            {
                                double ratio = 0.5;
                                C_co.row(face_id_viewer) = colors[space_id] * (1.0 - ratio) + Eigen::RowVector3d(0.8, 0.8, 0.8) * ratio;

                            }
                            else
                            {
                                int debug_color = 2;
                                C_co.row(face_id_viewer) = colors[space_id];
                                //C_co.row(face_id_viewer) = colors[debug_color];
                            }
                        }

                        space_appearance_count[space_id] += 1;
                    }
                }
                // store used spaces, do not record duplicates
                if (std::find(spaces.begin(), spaces.end(), space_id) == spaces.end())
                {
                    spaces.push_back(space_id);
                }

            }
            else
            {
                // this case should not happen, because we already distributed uncertain faces
                cout << "Error: cluster with multiple spaces after distributing uncertain faces!" << endl;
            }
        }
        viewer.data_list[myRender.groundMeshNum + myRender.axesMeshNum + meshList.size()].set_colors(C_co);

        {
            //// print used spaces
//                        cout << "used spaces: ";
//                        for (int i = 0; i < spaces.size(); ++i)
//                        {
//                            cout << spaces[i] << " ";
//                        }
                        //cout << endl;

                        ////print space appearance count
                        //cout << "space appearance count: ";
//                        for (int i = 0; i < space_appearance_count.size(); ++i)
//                        {
                        //	cout << space_appearance_count[i] << " ";

//                        }
                        //cout << endl;

//                        // total face number
                        //int total_face_num = meshList.back()->polyList.size();
                        //int apearance_face_num = 0;
//                        for (int i = 0; i < space_appearance_count.size(); ++i)
//                        {
//                            apearance_face_num += space_appearance_count[i];
//                        }
                        //cout << "total face number: " << total_face_num << ", apearance face number: " << apearance_face_num << endl;

                        ////compare viewer faces number with this face number
//                        if (total_face_num != viewer.data_list[myRender.groundMeshNum + myRender.axesMeshNum + meshList.size()].F.rows())
//                        {
                        //	cout << "Error: total face number " << total_face_num << " != viewer faces number " << viewer.data_list[myRender.groundMeshNum + myRender.axesMeshNum + meshList.size()].F.rows() << endl;
//                        }
        }
    }
}

void ConstructPartGeometry(/*const*/ ContactModel& optimized_contact_model,const vector<Eigen::RowVector3d> _colors, bool _has_boundary, RenderElements* _render)
{
	// visualize contact square meshes() NOTICE that this mesh is not exactly the contact region, it is offset from each contact polyline individually
    if (0)
    {
        vector<SurfaceMesh> contact_mesh;

        optimized_contact_model.BuildPartContacts(contact_mesh, _render, true, construction_max_offset, thin_edge_threshold);
        vector<OpenPolyMesh> contact_meshes(contact_mesh.size());
        for (int iCon = 0; iCon < contact_mesh.size(); ++iCon)
        {
            CgalMesh2OpenMesh(contact_mesh[iCon], contact_meshes[iCon]);

            cout << "Contact mesh for contact " << iCon << " has " << contact_meshes[iCon].n_vertices() << " vertices and "
                << contact_meshes[iCon].n_faces() << " faces." << endl;
        }
        // add the models to meshList for visualization
        vector<shared_ptr<PolyMesh<double>>> contact_meshes_PolyMeshtype;
        for (int i = 0; i < contact_mesh.size(); ++i)
        {
            shared_ptr<PolyMesh<double>> polyMesh = make_shared<PolyMesh<double>>();
            ConvertOpenMeshToPolyMesh(contact_meshes[i], *polyMesh);
            contact_meshes_PolyMeshtype.push_back(polyMesh);

            // add to meshList for visualization
            bool is_visible = false;
            addMesh(vector{ polyMesh }, true, nullptr, is_visible, nullptr, false);
        }
    }

    if (1)
    {
        vector<OpenPolyMesh> part_meshes(partGraph.GetPartNum());
        vector<OpenPolyMesh> swept_meshes;// swept meshes is the solid volume that used to intersect with global mesh to get final part meshes
        shared_ptr<std::vector<std::array<OpenMesh::Vec3f, 4>>> contact_quads;
        contact_quads = make_shared<std::vector<std::array<OpenMesh::Vec3f, 4>>>();
        std::vector<std::vector<std::array<OpenMesh::Vec3f, 4>>> part_contacts;

        if (!_has_boundary)
        {
            bool success = optimized_contact_model.BuildPartMeshes_Closed(&globalShapeMesh, part_meshes, _render, &swept_meshes, true, 
                crop_sphere_radius, thin_edge_threshold, construction_max_offset
                , &center_decomposed_vertices, &center_decomposed_faces, false, contact_quads.get(), &part_contacts);
			cout << "ConstructPartGeometry BuildPartMeshes_Closed success: " << success << endl;
        }
        else
        {
            cout << "WARNING ConstructPartGeometry globalMesh has boundary, not implement such case yet" << endl;
        }

        for (int iPart = 0; iPart < partGraph.GetPartNum(); ++iPart)
        {
            cout << "part_meshes for part " << iPart << " has " << part_meshes[iPart].n_vertices() << " vertices and "
                << part_meshes[iPart].n_faces() << " faces." << endl;
        }
        // add the swept_meshes models to meshList for visualization
        vector<shared_ptr<PolyMesh<double>>> swept_meshes_PolyMeshtype;
        for (int i = 0; i < swept_meshes.size(); ++i)
        {
            shared_ptr<PolyMesh<double>> polyMesh = make_shared<PolyMesh<double>>();
            ConvertOpenMeshToPolyMesh(swept_meshes[i], *polyMesh);
            swept_meshes_PolyMeshtype.push_back(polyMesh);
            // add to meshList for visualization
            vector<Eigen::RowVector3d> color{ _colors[i] };
            bool is_visible = false;
            addMesh(vector{ polyMesh }, true, &color, is_visible, nullptr, false);

            //string filename = "C:\\Users\\15539\\Desktop\\test\\contact_" + std::to_string(i) + ".obj";
            //OpenMesh::IO::write_mesh(swept_meshes[i], filename);
        }

        // add the models to meshList for visualization
        vector<shared_ptr<PolyMesh<double>>> part_meshes_PolyMeshtype;
        vector<string> part_display_names = MakePartDisplayNames(static_cast<int>(part_meshes.size()));
        for (int i = 0; i < part_meshes.size(); ++i)
        {
            shared_ptr<PolyMesh<double>> polyMesh = make_shared<PolyMesh<double>>();
            ConvertOpenMeshToPolyMesh(part_meshes[i], *polyMesh);
            part_meshes_PolyMeshtype.push_back(polyMesh);

            // add to meshList for visualization
            vector<Eigen::RowVector3d> color{ _colors[i] };
            bool is_visible = true;
            vector<string> display_name{ part_display_names[i] };
            addMesh(vector{ polyMesh }, true, &color, is_visible, &display_name, true);
        }

		// add 3 axis of reference edges of length thin_edge_threshold for visualization
		// middle point at origin
        if (1 && _render!= nullptr)
        {
			Eigen::Vector3d origin(0.0, 0.0, 0.0);
            vector<Eigen::Vector3d> axis_directions = {
                Eigen::Vector3d(1.0, 0.0, 0.0),
                Eigen::Vector3d(0.0, 1.0, 0.0),
                Eigen::Vector3d(0.0, 0.0, 1.0) };
			Eigen::Vector3d first_edge_end = origin + axis_directions[0] * thin_edge_threshold / 2.0;
			Eigen::Vector3d second_edge_end = origin - axis_directions[0] * thin_edge_threshold / 2.0;
            _render->AddEdge(first_edge_end, second_edge_end, Eigen::Vector3d(1.0, 0.0, 0.0));
			Eigen::Vector3d first_edge_end_y = origin + axis_directions[1] * thin_edge_threshold / 2.0;
            Eigen::Vector3d second_edge_end_y = origin - axis_directions[1] * thin_edge_threshold / 2.0;
			_render->AddEdge(first_edge_end_y, second_edge_end_y, Eigen::Vector3d(0.0, 1.0, 0.0));
			Eigen::Vector3d first_edge_end_z = origin + axis_directions[2] * thin_edge_threshold / 2.0;
            Eigen::Vector3d second_edge_end_z = origin - axis_directions[2] * thin_edge_threshold / 2.0;
			_render->AddEdge(first_edge_end_z, second_edge_end_z, Eigen::Vector3d(0.0, 0.0, 1.0));


        }

        partMeshList = part_meshes_PolyMeshtype;
        // set partMeshList_color as last ones of meshList_color
        partMeshList_color.clear();
        for (int i = partMeshList.size(); i > 0; --i)
        {
            partMeshList_color.push_back(meshList_color[meshList_color.size() - i]);
        }

        // save the abstract contact model
        if (0)
        {
            // construct the contact graph
            shared_ptr<ContactGraph<double>> contact_graph;
            contact_graph = make_shared<ContactGraph<double>>();
            vector<bool> atboundary;
            atboundary.assign(partGraph.GetPartNum(), false);
            int fixed_part_id = 0; // set the first part as fixed part
            atboundary[fixed_part_id] = true;
            contact_graph->buildAbstractGraph(partGraph.GetPartNum(), optimized_contact_model, atboundary);
            vector<vector<Eigen::Vector3d>> abstract_contacts = contact_graph->abstract_contacts_;
            // each vector<Eigen::Vector3d> in abstract_contacts is a size 4 vector representing a square
            // build each square as a mesh face, and arrange them in one mesh and write it
            OpenPolyMesh abstract_contact_mesh;
            for (int iContact = 0; iContact < abstract_contacts.size(); ++iContact)
            {
                // add vertices
                std::vector<OpenMesh::VertexHandle> face_vhandles;
                for (int iV = 0; iV < 4; ++iV)
                {
                    OpenMesh::Vec3f v_pos(static_cast<float>(abstract_contacts[iContact][iV].x()),
                        static_cast<float>(abstract_contacts[iContact][iV].y()),
                        static_cast<float>(abstract_contacts[iContact][iV].z()));
                    OpenMesh::VertexHandle vh = abstract_contact_mesh.add_vertex(v_pos);
                    face_vhandles.push_back(vh);
                }
                // add face
                abstract_contact_mesh.add_face(face_vhandles);
            }
            OpenMesh::IO::write_mesh(abstract_contact_mesh, "C:\\Users\\15539\\Desktop\\test\\abstrct_contact.obj");
        }


        // save parts_geometry to obj files
        if (0)
        {
            for (int iPart = 0; iPart < part_meshes.size(); ++iPart)
            {
                string filename = "C:\\Users\\15539\\Desktop\\test\\part_" + std::to_string(iPart) + ".obj";
                // write parts_geometry[iPart] to obj file
                OpenMesh::IO::write_mesh(part_meshes[iPart], filename);
            }
        }

        if (0) // debug
        {
            // build geometry and check for fabrication constraints
            // prepare for fragility test
            Eigen::MatrixXd globalShapeMeshV;
            Eigen::MatrixXi globalShapeMeshF;
            PolyMesh2Matrix(globalShapeMesh, globalShapeMeshV, globalShapeMeshF);
            // compute globalShapeMesh bounding box diagonal length
            Eigen::Vector3d min_v = globalShapeMeshV.colwise().minCoeff();
            Eigen::Vector3d max_v = globalShapeMeshV.colwise().maxCoeff();
            //double diag_length = (max_v - min_v).norm();
            double min_bounding_box_length = std::min({ max_v.x() - min_v.x(), max_v.y() - min_v.y(), max_v.z() - min_v.z() });
            double degree_threshold = 18.0;
            double distance_threshold = min_bounding_box_length * 0.02;
            FragileTest fragile_test(globalShapeMeshV, globalShapeMeshF);

            // test fragility

            // ----------------------- fragility test -----------------------
            //cout << "Fragile test distance_threshold: " << distance_threshold << endl;
            int num_sample_points = 5000;//15000;//
            bool is_fragile = fragile_test.Test(*contact_quads, degree_threshold, distance_threshold, num_sample_points, true);

            // render all the fragile points
            for (const auto& fragile_point : fragile_test.fragile_points_)
            {
                _render->AddPoint(fragile_point, Eigen::Vector3d(1.0, 0.0, 0.0));
				//print the fragile point
                cout << "fragile point: " << fragile_point.transpose() << endl;
            }
        }

    }
}

void SaveAssemblyModel(string output_file)
{
    if (dimension == 3)
    {
        if (contactModel == nullptr)
        {
            cout << "ERROR: contactModel == nullptr, cannot save contact model!" << endl;
            return;
        }

        // dimension file
        std::ofstream out_dimension(output_file + "\\dimension.txt");
        if (!out_dimension.is_open()) {
            throw std::runtime_error("Cannot open file for writing: " + output_file + "\\dimension.txt");
        }
        out_dimension << "3\n";
        out_dimension.close();

        // parameters file
        std::ofstream out_gui_parameters(output_file + "\\gui_parameters.txt");
        if (!out_gui_parameters.is_open()) {
            throw std::runtime_error("Cannot open file for writing: " + output_file + "\\gui_parameters.txt");
        }
        //save
        // geometry construction parameters
        out_gui_parameters << "thin_edge_threshold=" << thin_edge_threshold << "\n";
        out_gui_parameters << "construction_max_offset=" << construction_max_offset << "\n";
        out_gui_parameters << "min_contact_edge_length=" << min_contact_edge_length << "\n";
        out_gui_parameters << "crop_sphere_radius=" << crop_sphere_radius << "\n";
        // rank contacts weight
        out_gui_parameters << "weight_variance=" << weight_variance << "\n";
        out_gui_parameters << "weight_max_angle=" << weight_max_angle << "\n";
        out_gui_parameters << "weight_min_distance=" << weight_min_distance << "\n";
        // optimization parameters
        out_gui_parameters << "junction_u_bound=" << junction_u_bound[0] << "," << junction_u_bound[1] << "\n";
        out_gui_parameters << "junction_v_bound=" << junction_v_bound[0] << "," << junction_v_bound[1] << "\n";
        out_gui_parameters << "junction_w_bound=" << junction_w_bound[0] << "," << junction_w_bound[1] << "\n";
        out_gui_parameters << "key_t_bound=" << key_t_bound[0] << "," << key_t_bound[1] << "\n";
        out_gui_parameters << "key_center_offset_up_down_bound=" << key_center_offset_up_down_bound[0] << "," << key_center_offset_up_down_bound[1] << "\n";
        out_gui_parameters << "key_angle_bound=" << key_angle_bound[0] << "," << key_angle_bound[1] << "\n";
        out_gui_parameters << "offset_distance_experiment=" << offset_distance_experiment << "\n";
        out_gui_parameters << "joint_length_experiment=" << joint_length_experiment << "\n";
        out_gui_parameters << "num_key=" << num_key << "\n";
		out_gui_parameters << "num_seeds=" << num_seeds << "\n";
        out_gui_parameters.close();

        // save contact model
        contactModel->SaveContactModel(output_file);

        // save object models of parts
        for (int iPart = 0; iPart < partMeshList.size(); ++iPart)
        {
            partMeshList[iPart]->writeOBJModel((output_file + "\\part" + std::to_string(iPart) + ".obj").c_str());
        }
        cout << "Save partMeshList model to: " << output_file + "\\partX.obj" << endl;
        cout << "Save contact model finished!" << endl;
    }
}



///=========================================================================================///
///                                      Set Viewer UI
///=========================================================================================///

//// UI main function
void setViewerUI(igl::opengl::glfw::Viewer& viewer)
{
    viewer.plugins.push_back(&captureScreen);

    menu.callback_draw_viewer_window = [&]()
        {
            //// color preset:
            ImGui::GetStyle().Colors[ImGuiCol_WindowBg] = ImVec4(0.9f, 0.9f, 0.9f, 1.00f);
            ImGui::GetStyle().Colors[ImGuiCol_TitleBg] = ImVec4(0.9f, 0.9f, 0.9f, 1.00f);
            ImGui::GetStyle().Colors[ImGuiCol_TitleBgActive] = ImVec4(0.9f, 0.9f, 0.9f, 1.00f);
            ImGui::GetStyle().Colors[ImGuiCol_TitleBgCollapsed] = ImVec4(0.9f, 0.9f, 0.9f, 1.00f);

            ImGui::GetStyle().Colors[ImGuiCol_FrameBg] = ImVec4(1.0f, 1.0f, 1.0f, 1.00f);
            ImGui::GetStyle().Colors[ImGuiCol_FrameBgHovered] = ImVec4(1.0f, 1.0f, 1.0f, 0.50f);
            ImGui::GetStyle().Colors[ImGuiCol_FrameBgActive] = ImVec4(1.0f, 1.0f, 1.0f, 0.50f);

            ImGui::GetStyle().Colors[ImGuiCol_MenuBarBg] = ImVec4(0.9f, 0.9f, 0.9f, 1.00f);
            ImGui::GetStyle().Colors[ImGuiCol_Text] = ImVec4(0.0f, 0.0f, 0.0f, 1.00f);

            ImGui::GetStyle().Colors[ImGuiCol_PopupBg] = ImVec4(1.0f, 1.0f, 1.0f, 1.00f);

            //ImGui::TextWrapped();
            //// Define window position + size
            float menu_width = 240.f * menu.menu_scaling();

            //// Warning: do get the true windows width to relocate the menu, the viewer using highdpi (see Viewer.cpp to support highdpi display）
            int width_window, height_window;
            glfwGetWindowSize(viewer.window, &width_window, &height_window);

            ImGui::SetNextWindowPos(ImVec2(width_window - menu_width, 0.0f), ImGuiCond_Always);
            ImGui::SetNextWindowSize(ImVec2(0.0f, 0.0f), ImGuiCond_FirstUseEver);
            ImGui::SetNextWindowSizeConstraints(ImVec2(menu_width, -1.0f), ImVec2(menu_width, -1.0f));
            //ImGui::SetNextWindowSize(ImVec2(menu_width, height_window), ImGuiCond_FirstUseEver);
            //ImGui::SetNextWindowSizeConstraints(ImVec2(100.0f, -1.0f), ImVec2(width_window, height_window)); // Adjust constraints
            bool _viewer_menu_visible = true;
            ImGui::Begin(
                "Control Panel", &_viewer_menu_visible,
                ImGuiWindowFlags_NoSavedSettings | ImGuiWindowFlags_HorizontalScrollbar // window flags https://oprypin.github.io/crystal-imgui/ImGui/ImGuiWindowFlags.html
            );
            ImGui::PushItemWidth(ImGui::GetWindowWidth() * 0.4f);
            if (menu.callback_draw_viewer_menu) { menu.callback_draw_viewer_menu(); }
            ImGui::PopItemWidth();
            ImGui::End();
        };

    // Add content to the default menu window
    menu.callback_draw_viewer_menu = [&]()
        {
            //// global styles of UI
            float w = ImGui::GetContentRegionAvailWidth();
            float p = ImGui::GetStyle().FramePadding.x;
            float gap_between_controlGroups = 4.0f;

            float button_verticalGap = 2.0f;
            float button_horizontalGap = 4 * p;
            float button_width = (w - button_horizontalGap) / 2.f;

            ///////////////////////////////////////////////////////////////////////////
            //// Input & Output
            ///////////////////////////////////////////////////////////////////////////
            if (ImGui::CollapsingHeader("Input & Output", ImGuiTreeNodeFlags_DefaultOpen))
            {
                float head_scale = 1.3f;
                float gap_between_paraGroups = 8.0f;
                float half_width = (w - p) / 2.f;

                //// gap between the button group and head
                ImGui::Dummy(ImVec2(0.0f, 2.0f));

                if (ImGui::Button("Read folder(obj)", ImVec2(w, 0)))
                {
                    PuzzleFolder = igl::file_dialog_open();
                    if (PuzzleFolder.empty())
                        return;

                    ClearAll();

                    program_mode = ProgramMode::ReadPuzzle;
                    GetFolderPath_Win(PuzzleFolder, PuzzleFolder);

                    // read assembly example
                    meshList.clear();
                    visibleModelList.clear();
                    for (const auto& entry : std::filesystem::directory_iterator(PuzzleFolder))
                    {
                        //std::cout << entry.path() << std::endl;
                        std::string part_filename = entry.path().string();
                        if (part_filename.substr(part_filename.length() - 4, 4) == std::string(".obj"))
                        {
                            shared_ptr<PolyMesh<double>> polyMesh = make_shared<PolyMesh<double>>();
                            polyMesh->readOBJModel(part_filename.c_str(), false);

                            const bool isInscribeMesh = part_filename.find("inscribe") != std::string::npos;
							bool noTouchMeshFlag = false;
                            if (part_filename.find("no_touch") != std::string::npos)
                            {
                                cout << "NOTE: no_touch found "  << endl;
								noTouchMesh = polyMesh;
								noTouchMeshFlag = true;
                            }

                            if (noTouchMeshFlag == false)
                            {
                                if (isInscribeMesh)
                                {
                                    cout << "NOTE: inscribe found, id = " << meshList.size() << endl;
								    inscribe_ball_id = meshList.size();
							    }
                                meshList.push_back(polyMesh);
                                visibleModelList.push_back(true);
                            }
                        }
                    }
                    if (meshList.empty())
                    {
                        cout << "WARNING: no OBJ model found in " << PuzzleFolder << endl;
                        return;
                    }
                    if (inscribe_ball_id == -1)
                    {
                        shared_ptr<PolyMesh<double>> defaultInscribeBall = ReadDefaultInscribeBallMesh();
                        if (defaultInscribeBall != nullptr && SetInscribeBallTemplate(defaultInscribeBall))
                        {
                            Eigen::Vector3d default_center = inscribe_ball_template_center;
                            double default_radius = inscribe_ball_template_radius;
                            ComputeDefaultInscribeBall(default_center, default_radius);
                            inscribe_ball_center = default_center;
                            inscribe_ball_radius = default_radius;

                            shared_ptr<PolyMesh<double>> transformedBall = BuildInscribeBallMeshFromTemplate();
                            if (transformedBall != nullptr)
                            {
                                meshList.insert(meshList.begin(), transformedBall);
                                visibleModelList.insert(visibleModelList.begin(), true);
                                inscribe_ball_id = 0;
                                using_default_inscribe_ball = true;
                                cout << "NOTE: no user inscribe ball found. Loaded default ball at center "
                                    << inscribe_ball_center.transpose() << " with radius " << inscribe_ball_radius << endl;
                            }
                        }
                    }
					// if inscribe_ball_id != 0, move it the start of the meshList
                    if (inscribe_ball_id != -1 && inscribe_ball_id != 0)
                    {
                        std::swap(meshList[inscribe_ball_id], meshList[0]);
                        if (inscribe_ball_id < visibleModelList.size())
                        {
                            const bool visible = visibleModelList[inscribe_ball_id];
                            visibleModelList[inscribe_ball_id] = visibleModelList[0];
                            visibleModelList[0] = visible;
                        }
                        inscribe_ball_id = 0; // update the inscribe_ball_id
                    }
                    if (inscribe_ball_id == 0 && !using_default_inscribe_ball)
                    {
                        SyncInscribeBallControlsFromMesh();
                    }

                    if (inscribe_ball_id == 0)
                    {
						base_surface_model_id = inscribe_ball_id;
						global_shape_id = (meshList.size() > 1) ? 1 : 0;
                    }
                    else
                    {
                        base_surface_model_id = 0;
                        global_shape_id = 0;
                    }

                    cout << "base_surface_model_id = " << base_surface_model_id << ", global_shape_id = " << global_shape_id;
					cout << ", inscribe_ball_id = " << inscribe_ball_id << endl;

                    if (noTouchMesh != nullptr)
                    {
                        meshList.push_back(noTouchMesh);
                        visibleModelList.push_back(true);
                    }

					bool nive_triangulation = false;
					bool scale_mesh = false;
                    AfterReadModel(nive_triangulation, scale_mesh);

					cout << "meshlist size = " << meshList.size() << endl;
                }

                ImGui::Dummy(ImVec2(0.0f, 2.0f));

                ImGui::Text("Model Folder : %s", PuzzleFolder.c_str());

                ImGui::Dummy(ImVec2(0.0f, 2.0f));

				if (ImGui::Button("Save Decomposed Models", ImVec2(w, 0)))
                {
                    string output_file = igl::file_dialog_save();// include file name but no extension
                    if (output_file.empty())
                        return;

                    for (int iPart = 0; iPart < partMeshList.size(); ++iPart)
                    {
                        partMeshList[iPart]->writeOBJModel((output_file + std::to_string(iPart) + ".obj").c_str());
                    }
                    cout << "Save partMeshList model to: " << output_file + "X.obj" << endl;
                }

                if (inscribe_ball_id >= 0)
                {
                    ImGui::Dummy(ImVec2(0.0f, 2.0f));
                    ImGui::Text("Reference Shpere");
                    bool inscribe_ball_changed = false;
                    ImGui::PushItemWidth(w * 0.50f);
                    inscribe_ball_changed |= ImGui::InputDouble("Center X", &inscribe_ball_center[0], 0.05, 0.25, "%.2f");
                    inscribe_ball_changed |= ImGui::InputDouble("Center Y", &inscribe_ball_center[1], 0.05, 0.25, "%.2f");
                    inscribe_ball_changed |= ImGui::InputDouble("Center Z", &inscribe_ball_center[2], 0.05, 0.25, "%.2f");
                    inscribe_ball_changed |= ImGui::InputDouble("Radius", &inscribe_ball_radius, 0.05, 0.25, "%.2f");
                    ImGui::PopItemWidth();
                    if (inscribe_ball_changed)
                    {
                        ApplyInscribeBallControls();
                    }
                    if (ImGui::Button("Reset Shpere", ImVec2(button_width, 0)))
                    {
                        Eigen::Vector3d default_center;
                        double default_radius = 0.5;
                        if (ComputeDefaultInscribeBall(default_center, default_radius))
                        {
                            inscribe_ball_center = default_center;
                            inscribe_ball_radius = default_radius;
                            ApplyInscribeBallControls();
                        }
                    }
                }

                // create cenroids of parts by input number of parts
                static int part_num = 0;
                if (ImGui::InputInt("Part Number To Create", &part_num))
                {
                    if (meshList.empty() || global_shape_id < 0 || global_shape_id >= meshList.size())
                    {
                        cout << "NOTE void setViewerUI: please read a model folder before creating puzzle" << endl;
                    }

                    if (part_num > 1)
                    {
                        if (partGraph.GetPartNum() == part_num - 1)
                        {
                            partGraph.AddOnePart();
                        }
                        else
                        {
                            program_mode = ProgramMode::InputModel;

                            partGraph.Initialize(part_num);

                            myRender.DrawPartGraphOverlay(viewer, 0, partGraph);
                        }
                    }
                }
				// press 1,2,3 and drag with mouse to move along or rotate to x,y,z axis
                //
                if (ImGui::SliderInt("Part Center To Move", &PartIdToMoveCenter, -1, partGraph.GetPartNum() - 1))
                {
                    if (PartIdToMoveCenter != -1)
                    {
                        PartIdToChangeVelocity = -1;
                    }
                }
                if (ImGui::SliderInt("Part Velocity To Change", &PartIdToChangeVelocity, -1, partGraph.GetPartNum() - 1))
                {
                    if (PartIdToChangeVelocity != -1)
                    {
                        PartIdToMoveCenter = -1;
                    }
                }
                
				// input vertices id with space like: 0 2 5 6 to create faces of the graph
				static string face_vertex_ids;
				ImGui::InputText("Face Vertices", face_vertex_ids);
				if (ImGui::Button("Add Face", ImVec2(button_width * 0.5, 0)))
				{
					vector<int> face_ids;
					std::stringstream ss(face_vertex_ids);
					int id;
                    cout << "Add face with vertices: ";
					while (ss >> id)
					{
						face_ids.push_back(id);
						cout << id << " ";
					}
					partGraph.AddOrRemoveFace(face_ids);
					myRender.DrawPartGraphOverlay(viewer, 0, partGraph);
				}

                // read and save part graph
                {
                    ImGui::Text("Part Graph ");
                    ImGui::SameLine(0, button_horizontalGap);
                
                    if (ImGui::Button("Read G.", ImVec2(button_width * 0.5, 0)))
                    {
                        program_mode = ProgramMode::InputModel;
                
                        string input_file = igl::file_dialog_open();
                        if (input_file.empty())
                            return;
                
                        cout << "Read part graph from " << input_file << endl;
                        partGraph.ReadPartGraph(input_file);
                        part_num = partGraph.GetPartNum();
                        myRender.DrawPartGraphOverlay(viewer, 0, partGraph);
                    }
                    ImGui::SameLine(0, button_horizontalGap);
                    if (ImGui::Button("Save G.", ImVec2(button_width * 0.5, 0)))
                    {
                        string output_file = igl::file_dialog_save();// include file name but no extension
                        if (output_file.empty())
                            return;
                
                        cout << "Save part graph to " << output_file << endl;
                        partGraph.SavePartGraph(output_file + ".txt");
                    }
                }

                // read and save assembly model raw data
                {
                    ImGui::Text("Assembly Model ");
                    ImGui::SameLine(0, button_horizontalGap);

					// save all data files in a folder, and we will read all data files in the folder
                    if (ImGui::Button("Read A.", ImVec2(button_width * 0.5, 0)))
                    {
						string input_folder = igl::file_dialog_open();
						if (input_folder.empty())
							return;

                        if (dimension == 3)
                        {
                            program_mode = ProgramMode::InputModel;
                            GetFolderPath_Win(input_folder, input_folder);
                            cout << "Read assembly model from " << input_folder << endl;// C:\project\CoMotionPuzzle\NonSequentialAssembly\Data\Result\6\
                                                    
                            // read dimension
                            std::ifstream in_dimension(input_folder + "dimension.txt");
                            if (!in_dimension.is_open()) {
                                throw std::runtime_error("Cannot open file for reading: " + input_folder + "dimension.txt");
                            }
                            in_dimension >> dimension;
                            in_dimension.close();

							// read gui parameters
                            std::ifstream in_gui_parameters(input_folder + "gui_parameters.txt");
                            if (!in_gui_parameters.is_open()) {
                                //throw std::runtime_error("Cannot open file for reading: " + input_folder + "gui_parameters.txt");
								cout << "WARNING: gui_parameters.txt not found in " << input_folder << ", use default parameters." << endl;
                            }
                            else
                            {
                                std::string line;
                                while (std::getline(in_gui_parameters, line)) {
                                    if (line.empty()) continue;
                                    std::istringstream iss(line);
                                    std::string key, value;
                                    if (std::getline(iss, key, '=') && std::getline(iss, value)) {
                                        if (key == "thin_edge_threshold") thin_edge_threshold = std::stod(value);
                                        else if (key == "construction_max_offset") construction_max_offset = std::stod(value);
                                        else if (key == "min_contact_edge_length") min_contact_edge_length = std::stod(value);
                                        else if (key == "crop_sphere_radius") crop_sphere_radius = std::stod(value);
                                        else if (key == "weight_variance") weight_variance = std::stod(value);
                                        else if (key == "weight_max_angle") weight_max_angle = std::stod(value);
                                        else if (key == "weight_min_distance") weight_min_distance = std::stod(value);
                                        else if (key == "junction_u_bound") {
                                            std::stringstream ss(value); std::string v;
                                            std::getline(ss, v, ','); junction_u_bound[0] = std::stod(v);
                                            std::getline(ss, v, ','); junction_u_bound[1] = std::stod(v);
                                        }
                                        else if (key == "junction_v_bound") {
                                            std::stringstream ss(value); std::string v;
                                            std::getline(ss, v, ','); junction_v_bound[0] = std::stod(v);
                                            std::getline(ss, v, ','); junction_v_bound[1] = std::stod(v);
                                        }
                                        else if (key == "junction_w_bound") {
                                            std::stringstream ss(value); std::string v;
                                            std::getline(ss, v, ','); junction_w_bound[0] = std::stod(v);
                                            std::getline(ss, v, ','); junction_w_bound[1] = std::stod(v);
                                        }
                                        else if (key == "key_t_bound") {
                                            std::stringstream ss(value); std::string v;
                                            std::getline(ss, v, ','); key_t_bound[0] = std::stod(v);
                                            std::getline(ss, v, ','); key_t_bound[1] = std::stod(v);
                                        }
                                        else if (key == "key_center_offset_up_down_bound") {
                                            std::stringstream ss(value); std::string v;
                                            std::getline(ss, v, ','); key_center_offset_up_down_bound[0] = std::stod(v);
                                            std::getline(ss, v, ','); key_center_offset_up_down_bound[1] = std::stod(v);
                                        }
                                        else if (key == "key_angle_bound") {
                                            std::stringstream ss(value); std::string v;
                                            std::getline(ss, v, ','); key_angle_bound[0] = std::stod(v);
                                            std::getline(ss, v, ','); key_angle_bound[1] = std::stod(v);
                                        }
                                        else if (key == "offset_distance_experiment") offset_distance_experiment = std::stod(value);
                                        else if (key == "joint_length_experiment") joint_length_experiment = std::stod(value);
                                        else if (key == "num_key") num_key = std::stoi(value);
										else if (key == "num_seeds") num_seeds = std::stoi(value);
                                    }
                                }
                                in_gui_parameters.close();
                            }

                            // read graph and model
                            if (global_shape_id == -1)
                            {
                                cout << "NOTICE, please load global shape model first if not loaded! Or will use the base surface mesh as the global shape" << endl;
                                return;
                            }

                            partGraph.ReadPartGraph(input_folder + "part_graph.txt");

							//read the base_surface obj model
                            baseSurfaceMesh.clear();
							OpenMesh::IO::read_mesh<OpenPolyMesh>(baseSurfaceMesh, input_folder + "base_surface.obj");
                            if (!baseSurfaceMesh.has_face_normals())
                            {
                                baseSurfaceMesh.request_face_normals();
                                //cout << "WARNING BaseSurface::BaseSurface: face normals not given! automatic compute may give opposite direction" << endl;
                            }
                            baseSurfaceMesh.update_face_normals();
                            if (!baseSurfaceMesh.has_vertex_normals())
                            {
                                baseSurfaceMesh.request_vertex_normals();
                            }
                            baseSurfaceMesh.update_vertex_normals();

							// convert OpenMesh to PolyMesh
							shared_ptr<PolyMesh<double>> base_surface_PolyMesh = make_shared<PolyMesh<double>>();
							ConvertOpenMeshToPolyMesh(baseSurfaceMesh, *base_surface_PolyMesh);
                            vector<string> base_surface_display_name{ "Reference Sphere" };
							addMesh(vector<shared_ptr<PolyMesh<double>>>{base_surface_PolyMesh}, false, nullptr, true, &base_surface_display_name, true);
							base_surface_model_id = meshList.size() - 1;

							// load contact model
                            if (contactModel != nullptr)
                            {
                                delete contactModel;
                                contactModel = nullptr;
                            }
							contactModel = new ContactModel();
                            contactModel->LoadContactModel(input_folder,&baseSurfaceMesh, &partGraph);

							// handle global shape, if not loaded, use the base surface mesh
                            if (global_shape_id == -1)
                            {
                                global_shape_id = base_surface_model_id;
							}
							cout << "global_shape_id = " << global_shape_id << ", base_surface_model_id = " << base_surface_model_id << endl;
                            globalShapeMesh.clear();
                            ConvertPolyMeshToOpenMesh(*meshList[global_shape_id], globalShapeMesh);
                            if (!globalShapeMesh.has_face_normals())
                            {
                                globalShapeMesh.request_face_normals();
                            }
                            globalShapeMesh.update_face_normals();
                            if (!globalShapeMesh.has_vertex_normals())
                            {
                                globalShapeMesh.request_vertex_normals();
                            }
                            globalShapeMesh.update_vertex_normals();


                            // build parts geomerty
                            // paint faces
                            vector<Eigen::RowVector3d> colors(partGraph.GetPartNum());
                            for (int iPart = 0; iPart < partGraph.GetPartNum(); iPart++)
                            {
                                tinycolormap::Color color = tinycolormap::GetTurboColor(1.0 - double(iPart) / double(partGraph.GetPartNum()));
                                colors[iPart] = Eigen::RowVector3d(color.r(), color.g(), color.b());
                            }


                            contactModel->BuildInitialDecomposeMeshes(baseSurfaceMesh, center_decomposed_vertices, center_decomposed_faces, nullptr, nullptr, false);
							RenderElements temp_render;
                            ConstructPartGeometry(*contactModel, colors, !contactModel->IsClosed(), &temp_render);

                            myRender.DrawOverlay(viewer, 0, temp_render);// used for debugs


                        }
					}

                    ImGui::SameLine(0, button_horizontalGap);
                    if (ImGui::Button("Save A.", ImVec2(button_width * 0.5, 0)))
                    {
                        string output_file = igl::file_dialog_save();// include file name but no extension
                        if (output_file.empty())
                            return;

						// create a folder to save all data files
						std::filesystem::create_directory(output_file);
						cout << "Save assembly model in folder: " << output_file << endl;//C:\project\CoMotionPuzzle\NonSequentialAssembly\Data\Result\1

						SaveAssemblyModel(output_file);
                    }
                }

				// set tolerance and create fabrication assembly
				{
					ImGui::Text("Fabrication Model ");
                    static double offset_tolerance = 0.002;
                    ImGui::PushItemWidth(100);
					ImGui::InputDouble("offset", &offset_tolerance);
					ImGui::PopItemWidth();
					if (ImGui::Button("Create", ImVec2(button_width * 0.5, 0)))
					{
                        if (dimension == 3)
                        {
                            fabricatePartList.clear();
                            // offset the vertex toward the vertex normal
                            for (int iPart = 0; iPart < partMeshList.size(); ++iPart)
                            {
                                fabricatePartList.push_back(make_shared<PolyMesh<double>>());
                                *(fabricatePartList.back()) = *(partMeshList[iPart]);//deep copy

                                    Eigen::MatrixXd part_vertices;
                                    Eigen::MatrixXi part_faces;

                                    part_vertices.resize(fabricatePartList.back()->vertexList.size(), 3);
                                    part_faces.resize(fabricatePartList.back()->polyList.size(), 3);
                                    for (int iV = 0; iV < fabricatePartList.back()->vertexList.size(); ++iV)
                                    {
                                        part_vertices.row(iV) = fabricatePartList.back()->vertexList[iV]->pos;
                                    }
                                    for (int iF = 0; iF < fabricatePartList.back()->polyList.size(); ++iF)
                                    {
                                        if (fabricatePartList.back()->polyList[iF]->getVertices().size() != 3)
                                        {
                                            cout << "!!!!!!!!!!!!!!!!!!!!!!ERROR: void setViewerUI: fabricatePartList.back()->polyList[iF]->vertexList.size() != 3" << endl;
                                            return;
                                        }
                                        part_faces(iF, 0) = fabricatePartList.back()->polyList[iF]->vers[0]->verID;
                                        part_faces(iF, 1) = fabricatePartList.back()->polyList[iF]->vers[1]->verID;
                                        part_faces(iF, 2) = fabricatePartList.back()->polyList[iF]->vers[2]->verID;
                                    }

                                    Eigen::MatrixXd part_normals;

                                    igl::per_vertex_normals(part_vertices, part_faces, igl::PerVertexNormalsWeightingType::PER_VERTEX_NORMALS_WEIGHTING_TYPE_ANGLE, part_normals);

                                    if (fabricatePartList.back()->vertexList.size() != part_vertices.rows())
                                    {
                                        cout << "!!!!!!!!!!!!!!!!!!!!!!ERROR: void setViewerUI: fabricatePartList.back()->vertexList.size() != part_vertices.rows()" << endl;
                                        return;
                                    }
                                    RenderElements render;
									bool if_exist_nan = false;
                                    for (int iV = 0; iV < fabricatePartList.back()->vertexList.size(); ++iV)
                                    {
                                        Eigen::Vector3d normal_om(part_normals(iV, 0), part_normals(iV, 1), part_normals(iV, 2));
                                        if (std::isnan(part_normals(iV, 0)) || std::isnan(part_normals(iV, 1)) || std::isnan(part_normals(iV, 2)))
                                        {
                                            cout << "WARNING: void setViewerUI: igl computed part_normals has nan, do not offset, visualize the points in red" << endl;
											render.AddPoint(fabricatePartList.back()->vertexList[iV]->pos, Vector3d(1, 0, 0));
											if_exist_nan = true;
                                            continue;
                                        }
                                        fabricatePartList.back()->vertexList[iV]->pos -= normal_om * offset_tolerance;
                                    }
                                    myRender.DrawOverlay(viewer, 0, render);
                                    if (if_exist_nan)
                                    {
                                        cout << "!!!!!!!!!!!!!!!!!!!!!!ERROR: void setViewerUI: igl computed part_normals has nan for part "<< iPart <<", cannot proceed" << endl;
                                    }
							}

                            vector<string> fabricate_part_display_names = MakePartDisplayNames(static_cast<int>(fabricatePartList.size()));
                            addMesh(fabricatePartList, false, &partMeshList_color, true, &fabricate_part_display_names, true);
							cout << "finish create fabrication model from assembly model." << endl;
                        }

                    }
                    ImGui::SameLine(0, button_horizontalGap);
                    if (ImGui::Button("Save F.", ImVec2(button_width * 0.5, 0)))
                    {
						string output_file = igl::file_dialog_save();// include file name but no extension
						if (output_file.empty())
							return;

                        for (int iPart = 0; iPart < fabricatePartList.size(); ++iPart)
						{
							fabricatePartList[iPart]->writeOBJModel((output_file + std::to_string(iPart) + ".obj").c_str());
						}
                        cout << "Save fabrication model to: " << output_file + "X.obj" << endl;
                    }
				}
            }

            ///////////////////////////////////////////////////////////////////////////
            //// Design
            ///////////////////////////////////////////////////////////////////////////

            if (ImGui::CollapsingHeader("Design", ImGuiTreeNodeFlags_DefaultOpen))
            {
                ImGui::PushItemWidth(button_width * 0.5); // width in pixels                   
                ImGui::InputDouble("Joint Length", &joint_length_experiment, 0, 0, "%g");
                ImGui::SliderInt("Num Contact", &num_key, 0, 4);
				ImGui::SliderInt("Num Seeds", &num_seeds, 1, 20);
                ImGui::PopItemWidth();

                // create a button to construct shell assembly based on the selected part
                if (ImGui::Button("Decompose", ImVec2(button_width * 1.6, 0)))
                {
                    if (meshList.size() == 0)
                    {
                        cout << "NOTE puzzle not been read yet, not computing degree of freedom" << endl;
                    }
                    else if (partGraph.GetPartNum() <= 1)
                    {
                        cout << "NOTE please construct part graph with more than one part" << endl;
                    }
                    else if (program_mode == ProgramMode::InputModel)
                    {
                        partGraph.ComputeRelativeVelocity();// Following classes requires relative velocity information
                        
                        if (dimension == 3)
                        {
                            cout << "Start Decompose" << endl;
                            if (program_mode != ProgramMode::InputModel)
                            {
                                cout << "ERROR: program_mode != ProgramMode::InputModel please load global shape then load part graph!" << endl;
                                return;
                            }
                            auto t_start = std::chrono::high_resolution_clock::now();


                            // base_surface_model_id is the mesh to be decomposed by half-planes and initialize the contact on
                            // global_shape_id is the mesh used to construct the final global shape by intersecting contact with it
                            // when inscribe_ball_id > 0, we use the inscribe_ball_id as the base_surface_model_id instead
                            if (base_surface_model_id < 0 || global_shape_id < 0)
                            {
                                cout << "ERROR: base_surface_model_id < 0 || global_shape_id < 0, please set them first!" << endl;
                                return;
                            }
                            int& model_id = base_surface_model_id;
                            if (inscribe_ball_id >= 0)
                            {
                                //model_id = inscribe_ball_id;
                                //global_shape_id = 1;
                                if (inscribe_ball_id != 0)
                                {
                                    std::cout << "!!!!!!!!!!WARNING!!!!!!!!!!!!!!!: inscribe_ball_id is not 0" << std::endl;
                                }
                                if (base_surface_model_id != inscribe_ball_id)
                                {
                                    cout << "Warning: Unexpected base_surface_model_id != inscribe_ball_id" << endl;
                                }
                            }
                            baseSurfaceMesh.clear();
                            globalShapeMesh.clear();
                            OpenPolyMesh& open_poly_mesh = baseSurfaceMesh;
                            ConvertPolyMeshToOpenMesh(*meshList[model_id], open_poly_mesh);
                            OpenPolyMesh& global_shape_mesh = globalShapeMesh;
                            ConvertPolyMeshToOpenMesh(*meshList[global_shape_id], global_shape_mesh);
                            if (!global_shape_mesh.has_face_normals())
                            {
                                global_shape_mesh.request_face_normals();
                            }
                            global_shape_mesh.update_face_normals();
                            if (!global_shape_mesh.has_vertex_normals())
                            {
                                global_shape_mesh.request_vertex_normals();
                            }
                            global_shape_mesh.update_vertex_normals();

                            if (1)
                            {
                                // ==================================================================================================================================
                                // initialization
                                // ================================================================================================================================
                                int num_part = partGraph.GetPartNum();
                                vector<FaceCluster::ClusterInfo> face_clusters_distributed;
                                RenderElements render_elements;
                                vector<pair<RenderElements, int>> render_elements_other_mesh;// (overlay, and mesh id)

                                // paint faces
                                vector<Eigen::RowVector3d> colors(num_part);
                                for (int iPart = 0; iPart < num_part; iPart++)
                                {
                                    tinycolormap::Color color = tinycolormap::GetTurboColor(1.0 - double(iPart) / double(num_part));
                                    colors[iPart] = Eigen::RowVector3d(color.r(), color.g(), color.b());
                                }

                                Eigen::Vector3d plane_center = (inscribe_ball_id >= 0) ? inscribe_ball_center : Eigen::Vector3d(0, 0, 0);
                                MatrixXd C; MatrixXd C2; MatrixXd C3;
                                // notice that this also modify the partGraph topology inside
                                ComputeSpacePartition(open_poly_mesh, model_id, face_clusters_distributed, render_elements, render_elements_other_mesh,
                                    C, C2, C3, colors, plane_center);

                                // ###############################################################################################
                                // Two stage optimization, 1. topology, 2. optimize geometry
                                // ###############################################################################################

								// first drop very small contact edges to avoid bug
                                if (1)
                                {
									double very_small_length = 1e-3;
                                    // compute contact edge info
                                    vector<vector<int>> part_faces_temp(num_part);
                                    for (int iCluster = 0; iCluster < face_clusters_distributed.size(); ++iCluster)
                                    {
                                        const FaceCluster::ClusterInfo& cluster = face_clusters_distributed[iCluster];
                                        int space_id = cluster.space_ids_[0];
                                        part_faces_temp[space_id] = cluster.face_ids_[0];
                                    }
                                    BaseSurface base_surface_temp(open_poly_mesh);
                                    ShellAssembly shell_assembly_temp(&base_surface_temp);
                                    shell_assembly_temp.SetParts(part_faces_temp);

                                    const std::vector<Eigen::Vector2i>* contact_edge_id = partGraph.GetContactEdgesPointer();
                                    const vector<ShellAssembly::EdgeInfo>* contact_edge_info = shell_assembly_temp.GetEdgeInfo();

                                    vector<double> contact_edge_length(contact_edge_id->size(), 0.0);
                                    for (int iEdge = 0; iEdge < contact_edge_info->size(); ++iEdge)
                                    {
                                        int part1 = contact_edge_info->at(iEdge).part1_id_;
                                        int part2 = contact_edge_info->at(iEdge).part2_id_;
                                        if (part1 != -1 && part2 != -1)
                                        {
                                            // find the index of this edge in contact_edge_id
                                            int smaller_id = std::min(part1, part2);
                                            int larger_id = std::max(part1, part2);
                                            for (int iContact = 0; iContact < contact_edge_id->size(); ++iContact)
                                            {
                                                if ((contact_edge_id->at(iContact)[0] == smaller_id && contact_edge_id->at(iContact)[1] == larger_id))
                                                {
                                                    contact_edge_length[iContact] += shell_assembly_temp.GetEdgeLength(iEdge);
                                                    break;
                                                }
                                            }

                                        }
                                    }

                                    std::vector<Eigen::Vector2i> contact_edge_id_dropped;
                                    for (int iContact = 0; iContact < contact_edge_id->size(); ++iContact)
                                    {
                                        if (contact_edge_length[iContact] >= very_small_length)
                                        {
                                            contact_edge_id_dropped.push_back(contact_edge_id->at(iContact));
                                        }
                                    }
                                    partGraph.SetContactEdges(contact_edge_id_dropped);
                                    partGraph.ComputeRelativeVelocity();
                                    
                                }

                                // TODO maximize minimum contact edge length of all key contact pairs when searching contact topology
                                // because this is an optimization problem, and I don't bother to dive deep now
                                // we will delete the contact pairs with too short contact edge lengths, then search
                                // this way, the minimum contact edge length is maximized to some extent
                                PartGraph partGraph_drop = partGraph;// make a copy to keep the original one
                                //double min_contact_edge_length = 0.0;// set as 0.0 to disable dropping
                                int min_num_contact_edges = 0;// set as 0 to disable dropping
                                if (min_num_contact_edges > 0 || min_contact_edge_length > 0.0)
                                {
                                    // compute contact edge info
                                    vector<vector<int>> part_faces_temp(num_part);
                                    for (int iCluster = 0; iCluster < face_clusters_distributed.size(); ++iCluster)
                                    {
                                        const FaceCluster::ClusterInfo& cluster = face_clusters_distributed[iCluster];
                                        int space_id = cluster.space_ids_[0];
                                        part_faces_temp[space_id] = cluster.face_ids_[0];
                                    }
                                    BaseSurface base_surface_temp(open_poly_mesh);
                                    ShellAssembly shell_assembly_temp(&base_surface_temp);
                                    shell_assembly_temp.SetParts(part_faces_temp);

                                    const std::vector<Eigen::Vector2i>* contact_edge_id = partGraph_drop.GetContactEdgesPointer();
                                    const vector<ShellAssembly::EdgeInfo>* contact_edge_info = shell_assembly_temp.GetEdgeInfo();

                                    if (min_num_contact_edges > 0)
                                    {
                                        vector<int> contact_edge_number(contact_edge_id->size(), 0);
                                        for (int iEdge = 0; iEdge < contact_edge_info->size(); ++iEdge)
                                        {
                                            int part1 = contact_edge_info->at(iEdge).part1_id_;
                                            int part2 = contact_edge_info->at(iEdge).part2_id_;
                                            if (part1 != -1 && part2 != -1)
                                            {
                                                // find the index of this edge in contact_edge_id
                                                int smaller_id = std::min(part1, part2);
                                                int larger_id = std::max(part1, part2);
                                                for (int iContact = 0; iContact < contact_edge_id->size(); ++iContact)
                                                {
                                                    if ((contact_edge_id->at(iContact)[0] == smaller_id && contact_edge_id->at(iContact)[1] == larger_id))
                                                    {
                                                        contact_edge_number[iContact] += 1;
                                                        break;
                                                    }
                                                }
                                            }
                                        }

                                        std::vector<Eigen::Vector2i> contact_edge_id_dropped;
                                        for (int iContact = 0; iContact < contact_edge_id->size(); ++iContact)
                                        {
                                            if (contact_edge_number[iContact] > min_num_contact_edges)
                                            {
                                                contact_edge_id_dropped.push_back(contact_edge_id->at(iContact));
                                            }
                                        }
                                        partGraph_drop.SetContactEdges(contact_edge_id_dropped);

                                    }
                                    else
                                    {
                                        vector<double> contact_edge_length(contact_edge_id->size(), 0.0);
                                        for (int iEdge = 0; iEdge < contact_edge_info->size(); ++iEdge)
                                        {
                                            int part1 = contact_edge_info->at(iEdge).part1_id_;
                                            int part2 = contact_edge_info->at(iEdge).part2_id_;
                                            if (part1 != -1 && part2 != -1)
                                            {
                                                // find the index of this edge in contact_edge_id
                                                int smaller_id = std::min(part1, part2);
                                                int larger_id = std::max(part1, part2);
                                                for (int iContact = 0; iContact < contact_edge_id->size(); ++iContact)
                                                {
                                                    if ((contact_edge_id->at(iContact)[0] == smaller_id && contact_edge_id->at(iContact)[1] == larger_id))
                                                    {
                                                        contact_edge_length[iContact] += shell_assembly_temp.GetEdgeLength(iEdge);
                                                        break;
                                                    }
                                                }

                                            }
                                        }

                                        std::vector<Eigen::Vector2i> contact_edge_id_dropped;
                                        for (int iContact = 0; iContact < contact_edge_id->size(); ++iContact)
                                        {
                                            if (contact_edge_length[iContact] >= min_contact_edge_length)
                                            {
                                                contact_edge_id_dropped.push_back(contact_edge_id->at(iContact));
                                            }
                                        }
                                        partGraph_drop.SetContactEdges(contact_edge_id_dropped);
                                    }
                                }

                                bool _abstract_joint_search = true;// false; // 
                                ContactModel initial_contact_model;
                                ContactModel optimized_contact_model;
                                vector<ContactModel> passed_contacts_model;
                                vector<vector<array<ContactSquare, 2>>> optimized_contact;
                                vector<vector<vector<array<ContactSquare, 2>>>> passed_contacts;
                                double offset_distance = offset_distance_experiment;//0.05;//0.4//
                                double joint_length = joint_length_experiment;

                                // check whether the base mesh is closed
                                bool has_boundary = false;
                                for (auto he_it = global_shape_mesh.halfedges_begin(); he_it != global_shape_mesh.halfedges_end(); ++he_it) {
                                    if (global_shape_mesh.is_boundary(*he_it)) {
                                        has_boundary = true;
                                        break;
                                    }
                                }
                                if (has_boundary)
                                {
                                    cout << "!!!!!!!!!!!!!!WARNING!!!!!!!!!!!!!!: global mesh has boundary, cannot handle such case yet!" << endl;
                                }

                                if (_abstract_joint_search)
                                {
                                    // -------------------------------------------------------------------------------
                                    // find initial setting for the abstract joint search
                                    // -------------------------------------------------------------------------------

                                    PenroseContact contact_topology(partGraph_drop);
                                    bool successPenroseContact = contact_topology.RepeatedRandomSearch();
                                    bool is_continue = true;
                                    if (!successPenroseContact)
                                    {
                                        cout << "!!!!!!!!!!!!!!!WARNING!!!!!!!!!!!!! Penrose Contact Search failed, is continue? Please input 1 or 0: " << endl;
                                        cin >> is_continue;
                                    }
                                    if (!is_continue)
                                    {
                                        cout << "User stop the program because Penrose Contact Search failed" << endl;
                                        return;
                                    }

                                    vector<array<int, 2>> key_contact_pairs;// key contact pairs set as all the contact edges in partGraph_drop
                                    const std::vector<Eigen::Vector2i>& contact_edges_drop = *partGraph_drop.GetContactEdgesPointer();
                                    key_contact_pairs.resize(contact_edges_drop.size());
                                    for (int i = 0; i < contact_edges_drop.size(); ++i)
                                    {
                                        key_contact_pairs[i] = { contact_edges_drop[i][0], contact_edges_drop[i][1] };
                                        // make sure the order is from low to high
                                        if (key_contact_pairs[i][0] > key_contact_pairs[i][1])
                                        {
                                            std::swap(key_contact_pairs[i][0], key_contact_pairs[i][1]);
                                        }
                                    }
                                    vector<array<int, 2>> all_contact_pairs;// all_contact_pairs set as all the contact edges in partGraph
                                    const std::vector<Eigen::Vector2i>& all_contact_edges = *partGraph.GetContactEdgesPointer();
                                    all_contact_pairs.resize(all_contact_edges.size());
                                    for (int i = 0; i < all_contact_edges.size(); ++i)
                                    {
                                        all_contact_pairs[i] = { all_contact_edges[i][0], all_contact_edges[i][1] };
                                        // make sure the order is from low to high
                                        if (all_contact_pairs[i][0] > all_contact_pairs[i][1])
                                        {
                                            std::swap(all_contact_pairs[i][0], all_contact_pairs[i][1]);
                                        }
                                    }

                                    //vector<Eigen::Vector3d> key_relative_velocity;// relative velocity of the contact pair, pointing from key_contact_pairs[0] to key_contact_pairs[1]
                                    //const std::vector<Eigen::Vector3d>& part_velocity = *partGraph.GetPartVelocityPointer();
                                    //key_relative_velocity.reserve(key_contact_pairs.size());
                                    //for (const auto& contact_pair : key_contact_pairs)
                                    //{
                                    //    // relative velocity from contact_pair[0] to contact_pair[1]
                                    //    Eigen::Vector3d v0 = part_velocity[contact_pair[0]];
                                    //    Eigen::Vector3d v1 = part_velocity[contact_pair[1]];
                                    //    Eigen::Vector3d relative_velocity = v1 - v0;
                                    //    key_relative_velocity.push_back(relative_velocity);
                                    //}

                                    if (!open_poly_mesh.has_face_normals())
                                    {
                                        open_poly_mesh.request_face_normals();
                                        //cout << "WARNING BaseSurface::BaseSurface: face normals not given! automatic compute may give opposite direction" << endl;
                                    }
                                    open_poly_mesh.update_face_normals();
                                    if (!open_poly_mesh.has_vertex_normals())
                                    {
                                        open_poly_mesh.request_vertex_normals();
                                    }
                                    open_poly_mesh.update_vertex_normals();

                                    partGraph.ComputeRelativeVelocity();// Following classes requires relative velocity information

                                    // ========== ========== ========== ========== ========== ========== ==========
                                    // SEARCH
                                    // ========== ========== ========== ========== ========== ========== ==========

                                    initial_contact_model.Initialization(&open_poly_mesh, !has_boundary, &partGraph /*partGraph_drop*/, all_contact_pairs, plane_center);
                                    NumKey.assign(all_contact_pairs.size(), 3);
                                    KeyOrientation.assign(all_contact_pairs.size(), vector<bool>{ true, false, /*false,*/ true });
                                    if (num_key > 0 && num_key <= 4)
                                    {

                                        NumKey.assign(all_contact_pairs.size(), num_key);
                                        KeyOrientation.resize(all_contact_pairs.size());
                                        for (int i = 0; i < all_contact_pairs.size(); ++i)
                                        {
                                            if (num_key == 1)
                                            {
                                                KeyOrientation[i] = vector<bool>{ true /*false*/ };
                                            }
                                            else if (num_key == 2)
                                            {
                                                KeyOrientation[i] = vector<bool>{ true, false /*true*/ /*,false, true*/ };
                                            }
                                            else if (num_key == 3)
                                            {
                                                KeyOrientation[i] = vector<bool>{ true, false, /*false,*/ true };
                                            }
                                            else if (num_key == 4)
                                            {
                                                KeyOrientation[i] = vector<bool>{ true, false, true, false };//used for debug here true, false, false, false
                                            }
                                        }
                                        if (num_key == 2)
                                        {
                                            //KeyOrientation[1] = vector<bool>{ true, true /*false*/ /*,false, true*/ };
                                        }
                                    }
                                    for (int i = 0; i < all_contact_pairs.size(); ++i)
                                    {
                                        bool is_key = std::find(key_contact_pairs.begin(), key_contact_pairs.end(), all_contact_pairs[i]) != key_contact_pairs.end();
                                        if (!is_key)
                                        {
                                            NumKey[i] = 0;
                                            KeyOrientation[i].clear();
										}
									}

                                    const vector<int>& number_key = NumKey;
                                    const vector<vector<bool>>& key_orientation = KeyOrientation;

                                    InitialPosition initial_position(open_poly_mesh, face_clusters_distributed, /*key_contact_pairs*/all_contact_pairs, partGraph);
                                    initial_position.FindInitialContact(number_key, key_orientation, offset_distance, joint_length, initial_contact_model, &render_elements, false);

									// construct a initial decomposation, the contact that is initialized on this decomposation
                                    ContactModel initial_decompose;
                                    initial_decompose.Initialization(&open_poly_mesh, !has_boundary, &partGraph /*partGraph_drop*/, all_contact_pairs, plane_center);
                                    vector<int> NoKey(all_contact_pairs.size(), 0);
                                    vector<vector<bool>> NoKeyOrientation(all_contact_pairs.size(), vector<bool>());
									InitialPosition initialize_decompose(open_poly_mesh, face_clusters_distributed, all_contact_pairs, partGraph);
                                    initialize_decompose.FindInitialContact(NoKey, NoKeyOrientation, 0.0, 0.0, initial_decompose, nullptr, false);
									initial_decompose.BuildInitialDecomposeMeshes(open_poly_mesh, center_decomposed_vertices, center_decomposed_faces, nullptr, nullptr, false);
									////add initial_decompose_meshes to meshList for visualization                                                
         //                           vector<shared_ptr<PolyMesh<double>>> initial_decompose_meshes_PolyMeshtype0;
         //                           for (int i = 0; i < initial_decompose_meshes.size(); ++i)
         //                           {
         //                               shared_ptr<PolyMesh<double>> polyMesh = make_shared<PolyMesh<double>>();
         //                               ConvertOpenMeshToPolyMesh(initial_decompose_meshes[i], *polyMesh);
         //                               initial_decompose_meshes_PolyMeshtype0.push_back(polyMesh);
         //                           }
									//addMesh(initial_decompose_meshes_PolyMeshtype0, true, &colors);

									//// save the initial contact model

									//for (int iPart = 0; iPart < partGraph.GetPartNum(); ++iPart)
         //                           {
									//	OpenPolyMesh part_mesh;
									//	Matrix2PolyMesh(part_mesh, center_decomposed_vertices[iPart], center_decomposed_faces[iPart]);
         //                               //write obj
									//	OpenMesh::IO::write_mesh(part_mesh, "C:\\project\\CoMotionPuzzle\\NonSequentialAssembly\\Data\\part_" + std::to_string(iPart) + "_initial.obj");
         //                           }
         //                           return;

                                    // This  can render initial contact
                                    //ConstructPartGeometry(initial_contact_model, colors, has_boundary, &render_elements);

                                    auto t_finish_initialization= std::chrono::high_resolution_clock::now();

                                    if (1)
                                    {
                                        //OpenPolyMesh* center_sphere = nullptr;
                                        //if (crop_center_sphere && inscribe_ball_id >= 0)
                                        //{
                                        //    // in this case, open_poly_mesh is the sphere mesh with radius = 0.5
                                        //    center_sphere = &open_poly_mesh;
                                        //}

                                        bool found_result = false;
                                        std::chrono::time_point<std::chrono::high_resolution_clock> t_finish_kinematic_search;
                                        if (1)
                                        {
                                            // prepare no touch mesh
											bool set_no_touch_mesh = false;
                                            SurfaceMeshExact no_touch_on_sphere;
                                            if (noTouchMesh != nullptr)
                                            {
                                                set_no_touch_mesh = true;
                                                SurfaceMeshExact no_touch_mesh;
                                                // convert noTouchMesh to SurfaceMeshExact by adding vertices and faces, not calling any functions
                                                vector<vertex_descriptor> no_touch_vertices;
                                                for (auto iV = 0; iV < noTouchMesh->vertexList.size(); ++iV)
                                                {
                                                    Eigen::Vector3d v = noTouchMesh->vertexList[iV]->pos;
                                                    vertex_descriptor vd = no_touch_mesh.add_vertex(SurfaceMeshExact::Point(v[0], v[1], v[2]));
                                                    no_touch_vertices.push_back(vd);
                                                }
                                                for (auto iF = 0; iF < noTouchMesh->polyList.size(); ++iF)
                                                {
                                                    vector<vertex_descriptor> face_vds;
                                                    for (auto v_idx : noTouchMesh->polyList[iF]->vers)
                                                    {
                                                        face_vds.push_back(no_touch_vertices[v_idx->verID]);
                                                    }
                                                    no_touch_mesh.add_face(face_vds);
                                                }

                                                if (1)
                                                {
													no_touch_on_sphere = no_touch_mesh;
                                                }
                                                else if (0)
                                                {
                                                    SurfaceMeshExact sphere_mesh;
                                                    //convert open_poly_mesh to SurfaceMeshExact by adding vertices and faces, not calling any functions
                                                    vector<vertex_descriptor> sphere_vertices;
                                                    for (auto v_it = open_poly_mesh.vertices_begin(); v_it != open_poly_mesh.vertices_end(); ++v_it)
                                                    {
                                                        OpenPolyMesh::Point p = open_poly_mesh.point(*v_it);
                                                        vertex_descriptor vd = sphere_mesh.add_vertex(SurfaceMeshExact::Point(p[0], p[1], p[2]));
                                                        sphere_vertices.push_back(vd);
                                                    }
                                                    for (auto f_it = open_poly_mesh.faces_begin(); f_it != open_poly_mesh.faces_end(); ++f_it)
                                                    {
                                                        vector<vertex_descriptor> face_vds;
                                                        for (auto fv_it = open_poly_mesh.fv_begin(*f_it); fv_it != open_poly_mesh.fv_end(*f_it); ++fv_it)
                                                        {
                                                            face_vds.push_back(sphere_vertices[fv_it->idx()]);
                                                        }
                                                        sphere_mesh.add_face(face_vds);
                                                    }
                                                    // compute no touch on sphere

                                                    cout << "compute no touch on sphere" << endl;
                                                    compute_no_touch_on_sphere(&no_touch_mesh, sphere_mesh, no_touch_on_sphere, &render_elements);
                                                    cout << "finish compute no touch on sphere" << endl;

                                                    // add projected mesh on sphere to visualization
                                                    if (0)
                                                    {
                                                        // convert no_touch_on_sphere back to PolyMesh for visualization
                                                        Eigen::MatrixXd v_tmp;
                                                        Eigen::MatrixXi f_tmp;
                                                        v_tmp.resize(no_touch_on_sphere.number_of_vertices(), 3);
                                                        int vidx = 0;
                                                        for (auto v_it = no_touch_on_sphere.vertices_begin(); v_it != no_touch_on_sphere.vertices_end(); ++v_it)
                                                        {
                                                            SurfaceMeshExact::Point p = no_touch_on_sphere.point(*v_it);
                                                            v_tmp.row(vidx) = Eigen::Vector3d(p[0], p[1], p[2]);
                                                            vidx++;
                                                        }
                                                        f_tmp.resize(no_touch_on_sphere.number_of_faces(), 3);
                                                        int fidx = 0;
                                                        for (auto f : no_touch_on_sphere.faces()) {
                                                            int vidx_in_face = 0;
                                                            for (auto vd : CGAL::vertices_around_face(no_touch_on_sphere.halfedge(f), no_touch_on_sphere)) {
                                                                // vd is a vertex_descriptor
                                                                f_tmp(fidx, vidx_in_face) = static_cast<std::size_t>(vd);
                                                                ++vidx_in_face;
                                                            }
                                                            ++fidx;
                                                        }
                                                        shared_ptr<PolyMesh<double>> no_touch_on_sphere_PolyMeshtype = make_shared<PolyMesh<double>>();
                                                        no_touch_on_sphere_PolyMeshtype->fromEigenMesh(v_tmp, v_tmp, f_tmp);

                                                        addMesh(vector<shared_ptr<PolyMesh<double>>>{ no_touch_on_sphere_PolyMeshtype }, true, nullptr, true, nullptr, false);
                                                    }
                                                }
                                            }

                                            // as is implemented in ContactModel::SetInitialModel
                                            // initial square size:
                                            // l_down = offset distance
                                            // l_up = 0
                                            // l_back = joint_length / 2.0
                                            // l_forward_ = joint_length / 2.0
                                            array<double, 2> key_l_forward_bound = { 0.0, joint_length };
                                            array<double, 2> key_l_back_bound = { 0.0, joint_length };
                                            array<array<double, 2>, 8> general_box_constraints{
                                                junction_u_bound,
                                                junction_v_bound,
                                                junction_w_bound,
                                                key_t_bound,
                                                key_center_offset_up_down_bound,
                                                key_l_forward_bound,
                                                key_l_back_bound,
                                                key_angle_bound
                                            };
                                            cout << "start general key search optimization" << endl;
                                            tolerance_equal = 1e-7;
                                            cout << "tolerance_equal set to " << tolerance_equal << endl;

                                            // generate seeds
                                            //int num_seeds = 5;
                                            vector<int> seeds;
                                            for (int s = 1; s <= num_seeds; ++s)
                                            {
                                                seeds.push_back(s);
                                                //seeds.push_back(s+4);
                                            }
                                            std::vector<std::vector<ContactModel>> all_results_per_thread;
                                            all_results_per_thread.resize(seeds.size());
                                            //igl::parallel_for(seeds.size(), [&](int i) {
                                            //    GeneralKeySearchInfo key_search_info(&initial_contact_model, &partGraph,
                                            //        lp_tolerance, tolerance_t, rank_tolerance, tolerance_equal);
                                            //    key_search_info.SetBoxConstraints(general_box_constraints);
                                            //
                                            //    GeneralKeySearch key_search(&key_search_info);
                                            //
                                            //    int seed = seeds[i];
                                            //    double final_objective = key_search.Search(seed);
                                            //    //cout << "finish general key search optimization, final_objective = " << final_objective << endl;
                                            //    //optimized_contact_model = *key_search_info.GetContact();
                                            //    //optimized_contact_model.UpdateContactPolylines_DefaultOffsetDirection();
                                            //
                                            //    all_results_per_thread[i] = *key_search.GetPassedContacts();
                                            //    });
                                            for (int i = 0; i < seeds.size(); ++i)
                                            {
                                                GeneralKeySearchInfo key_search_info(&initial_contact_model, &partGraph,
                                                    lp_tolerance, tolerance_t, rank_tolerance, tolerance_equal);
                                                key_search_info.SetBoxConstraints(general_box_constraints);
                                                if (set_no_touch_mesh)
                                                {
													key_search_info.SetRegionCannotTouched(no_touch_on_sphere);
                                                }

                                                GeneralKeySearch key_search(&key_search_info);

                                                int seed = seeds[i];
                                                double final_objective = key_search.Search(seed);
                                                //cout << "finish general key search optimization, final_objective = " << final_objective << endl;
                                                //optimized_contact_model = *key_search_info.GetContact();
                                                //optimized_contact_model.UpdateContactPolylines_DefaultOffsetDirection();

                                                all_results_per_thread[i] = *key_search.GetPassedContacts();
                                            }
                                            for (const auto& thread_results : all_results_per_thread) {
                                                passed_contacts_model.insert(passed_contacts_model.end(), thread_results.begin(), thread_results.end());
                                            }
                                            cout << "finish general key search optimization" << endl;
                                            t_finish_kinematic_search = std::chrono::high_resolution_clock::now();


                                            for (int i = 0; i < passed_contacts_model.size(); ++i)
                                            {
                                                passed_contacts_model[i].UpdateContactPolylines_DefaultOffsetDirection();
                                            }

                                            RankContacts rank_contacts(passed_contacts_model);
											rank_contacts.SetWeights(weight_variance, weight_max_angle, weight_min_distance);
                                            vector<int> ranked_indices;
                                            rank_contacts.Rank(ranked_indices);

                                            // save the passed_contacts_model for visualization of the kinematic search progress
                                            // save the abstract contact model
                                            if (0)
                                            {
                                                for (int j = ranked_indices.size() - 1; j >=0 ; --j)
                                                {
                                                    int i = ranked_indices[j]; // Get the actual index from the ranked list

                                                    // construct the contact graph
                                                    shared_ptr<ContactGraph<double>> contact_graph;
                                                    contact_graph = make_shared<ContactGraph<double>>();
                                                    vector<bool> atboundary;
                                                    atboundary.assign(partGraph.GetPartNum(), false);
                                                    int fixed_part_id = 0; // set the first part as fixed part
                                                    atboundary[fixed_part_id] = true;
                                                    contact_graph->buildAbstractGraph(partGraph.GetPartNum(), passed_contacts_model[i], atboundary);
                                                    vector<vector<Eigen::Vector3d>> abstract_contacts = contact_graph->abstract_contacts_;
                                                    // each vector<Eigen::Vector3d> in abstract_contacts is a size 4 vector representing a square
                                                    // build each square as a mesh face, and arrange them in one mesh and write it
                                                    OpenPolyMesh abstract_contact_mesh;
                                                    for (int iContact = 0; iContact < abstract_contacts.size(); ++iContact)
                                                    {
                                                        // add vertices
                                                        std::vector<OpenMesh::VertexHandle> face_vhandles;
                                                        for (int iV = 0; iV < 4; ++iV)
                                                        {
                                                            OpenMesh::Vec3f v_pos(static_cast<float>(abstract_contacts[iContact][iV].x()),
                                                                static_cast<float>(abstract_contacts[iContact][iV].y()),
                                                                static_cast<float>(abstract_contacts[iContact][iV].z()));
                                                            OpenMesh::VertexHandle vh = abstract_contact_mesh.add_vertex(v_pos);
                                                            face_vhandles.push_back(vh);
                                                        }
                                                        // add face
                                                        abstract_contact_mesh.add_face(face_vhandles);
                                                    }
                                                    OpenMesh::IO::write_mesh(abstract_contact_mesh, string("C:\\Users\\15539\\Desktop\\test\\passed_abstract_contacts\\") + "abstrct_contact" + std::to_string(ranked_indices.size()-j) + ".obj");
                                                }
                                            }

                                            vector<ContactModel> real_passed_contacts;
                                            tolerance_equal = 1e-4;//1e-3;// 
                                            cout << "tolerance_equal set to " << tolerance_equal << endl;

                                            // build geometry and check for fabrication constraints
                                            // prepare for fragility test
                                            Eigen::MatrixXd globalShapeMeshV;
                                            Eigen::MatrixXi globalShapeMeshF;
                                            PolyMesh2Matrix(globalShapeMesh, globalShapeMeshV, globalShapeMeshF);
                                            //// compute globalShapeMesh bounding box diagonal length
                                            Eigen::Vector3d min_v = globalShapeMeshV.colwise().minCoeff();
                                            Eigen::Vector3d max_v = globalShapeMeshV.colwise().maxCoeff();
                                            double min_bounding_box_length = std::min({ max_v.x() - min_v.x(), max_v.y() - min_v.y(), max_v.z() - min_v.z() });
                                            //double diag_length = (max_v - min_v).norm();
                                            double degree_threshold = 18.0;
                                            double distance_threshold = min_bounding_box_length * 0.02;
                                            FragileTest fragile_test(globalShapeMeshV, globalShapeMeshF);
                                            if (1)
                                            {
                                                std::atomic<bool> found_valid = false;
                                                std::mutex result_mtx;
                                                std::cout << "Starting validation of ranked contacts, total number to check: " << ranked_indices.size() << std::endl;

                                                // Iterate through indices in the ranked order
                                                //igl::parallel_for(ranked_indices.size(), [&](int j) {
                                                int count_fail = 0;
                                                int count_build_mesh_fail = 0;
												int count_global_fragile = 0;
												int contact_fragile_count = 0;
                                                int count_not_a_solution = 0;
                                                int count_non_unique = 0;
                                                int count_checked = 0;
                                                for (int j = 0; j < ranked_indices.size(); ++j) {
                                                    int i = ranked_indices[j]; // Get the actual index from the ranked list

                                                    if (found_valid.load()) {
                                                        // This check might be slightly redundant within a single thread loop,
                                                        // but emphasizes the "break early" logic.
                                                        break; //return
                                                    }

                                                    count_checked++;
                                                    bool log_info = false;


													// --------------- build part meshes for the current contact model ---------------
                                                    shared_ptr<std::vector<std::array<OpenMesh::Vec3f, 4>>> contact_quads;
                                                    contact_quads = make_shared<std::vector<std::array<OpenMesh::Vec3f, 4>>>();
                                                    std::vector<std::vector<std::array<OpenMesh::Vec3f, 4>>> part_contacts;

                                                    vector<OpenPolyMesh> passed_contact_meshes(partGraph.GetPartNum());
                                                    bool build_success = false;
                                                    if (!has_boundary)
                                                    {
                                                        build_success = passed_contacts_model[i].BuildPartMeshes_Closed(&global_shape_mesh, passed_contact_meshes, nullptr, nullptr, log_info, 
                                                            crop_sphere_radius,thin_edge_threshold,construction_max_offset, &center_decomposed_vertices, &center_decomposed_faces,false, contact_quads.get(),&part_contacts);
                                                    }
                                                    if (!build_success)
                                                    {
                                                        cout << "passed_contacts_model[" << i << "] BuildPartMeshes failed!" << endl;
                                                        count_build_mesh_fail++;
                                                        continue; // return
                                                    }

                                                    // ----------------------- fragility test -----------------------
                                                    //cout << "Fragile test distance_threshold: " << distance_threshold << endl;
                                                    if (0) // TODO set to 1 to enable fragile test, which can discard many good results, need a smart postprocessing to avoid that
                                                    {
                                                        int num_sample_points = 5000;//15000;//
                                                        bool is_fragile = fragile_test.Test(*contact_quads, degree_threshold, distance_threshold, num_sample_points);
                                                        if (is_fragile)
                                                        {
                                                            cout << "passed_contacts_model[" << i << "] failed Global Shape fragile test!" << endl;
                                                            count_global_fragile++;
                                                            continue; // return
                                                        }
                                                        //cout << "Fragile test result: is_fragile = " << is_fragile << endl;
                                                        //// render the points
                                                        //for (int i = 0; i < fragile_test.fragile_points_.size(); ++i)
                                                        //{
                                                        //    _render->AddPoint(fragile_test.fragile_points_[i], Eigen::Vector3d(1.0, 0.0, 1.0));
                                                        //}

                                                        ContactFragileTest contact_fragile_test(part_contacts);
                                                        bool is_contact_fragile = contact_fragile_test.Test(degree_threshold, distance_threshold);
                                                        if (is_contact_fragile)
                                                        {
                                                            cout << "passed_contacts_model[" << i << "] failed Contact fragile test!" << endl;
                                                            contact_fragile_count++;
                                                            continue; // return
                                                        }
                                                    }
													// ----------------------- kinematic test -----------------------

                                                    // add the models to meshList for visualization
                                                    vector<shared_ptr<PolyMesh<double>>> contact_meshes_PolyMeshtype0;
                                                    for (int i = 0; i < passed_contact_meshes.size(); ++i)
                                                    {
                                                        shared_ptr<PolyMesh<double>> polyMesh = make_shared<PolyMesh<double>>();
                                                        ConvertOpenMeshToPolyMesh(passed_contact_meshes[i], *polyMesh);
                                                        contact_meshes_PolyMeshtype0.push_back(polyMesh);
                                                    }

                                                    vector<bool> atboundary0;
                                                    atboundary0.assign(contact_meshes_PolyMeshtype0.size(), false);
                                                    if (fixed_part >= 0 && fixed_part < atboundary0.size())
                                                    {
                                                        atboundary0[fixed_part] = true;
                                                    }
                                                    else
                                                    {
                                                        atboundary0[0] = true;
                                                    }
                                                    int target_motion_status_id0 = -1;
                                                    Eigen::VectorXd dummy_velocity;
                                                    // render will cause problem in parallel computing
                                                    ValidateTargetMotion(contact_meshes_PolyMeshtype0, atboundary0, partGraph, dummy_velocity, target_motion_status_id0, false, log_info);

                                                    if (target_motion_status_id0 == 2)
                                                    {
                                                        bool expected = false;
                                                        if (found_valid.compare_exchange_strong(expected, true)) {
                                                            // This thread "won the race". It is responsible for saving the result.
                                                            std::lock_guard<std::mutex> lock(result_mtx);
                                                            real_passed_contacts.push_back(passed_contacts_model[i]);
                                                            std::cout << "Thread found valid contact model at original index " << i << " and saved it. Signalling others to stop." << std::endl;
                                                        }
                                                    }
                                                    else if (target_motion_status_id0 == 1)
                                                    {
                                                        count_not_a_solution++;
                                                    }
                                                    else if (target_motion_status_id0 == 3)
                                                    {
                                                        count_non_unique++;
                                                    }
                                                }
                                                //count_fail = count_build_mesh_fail + count_not_a_solution + count_non_unique+ count_global_fragile;
                                                cout << "Validation complete. Total to check " << ranked_indices.size()
                                                    << ", Total checked: " << count_checked
                                                    << ", Valid found: " << real_passed_contacts.size()
                                                    << ", Build mesh fail: " << count_build_mesh_fail
													<< ", Global Fragile: " << count_global_fragile
													<< ", Contact Fragile: " << contact_fragile_count
                                                    << ", Not a solution: " << count_not_a_solution
                                                    << ", Non-unique: " << count_non_unique
                                                    //<< ", Other fails: " << (count_fail - count_build_mesh_fail - count_global_fragile - contact_fragile_count - count_not_a_solution - count_non_unique)
                                                    << std::endl;
                                            }

                                            if (real_passed_contacts.size() == 0)
                                            {
                                                cout << "##################WARNING: no valid contact model found in key search!" << endl;
                                                found_result = false;
												// visualize one of the top ranked contact models
												cout << "Visualizing the top ranked contact model for debug..." << endl;
                                                //int visualize_index = ranked_indices[0];
                                                int visualize_index = 0;
                                                optimized_contact_model = passed_contacts_model[visualize_index];
                                                if (1)
                                                {
                                                    vector<SurfaceMesh> contact_mesh;
                                                    optimized_contact_model.BuildPartContacts(contact_mesh, &render_elements, true, construction_max_offset, thin_edge_threshold);
                                                    vector<OpenPolyMesh> contact_meshes(contact_mesh.size());
                                                    for (int iCon = 0; iCon < contact_mesh.size(); ++iCon)
                                                    {
                                                        CgalMesh2OpenMesh(contact_mesh[iCon], contact_meshes[iCon]);

                                                        cout << "Contact mesh for contact " << iCon << " has " << contact_meshes[iCon].n_vertices() << " vertices and "
                                                            << contact_meshes[iCon].n_faces() << " faces." << endl;
                                                    }
                                                    // add the models to meshList for visualization
                                                    vector<shared_ptr<PolyMesh<double>>> contact_meshes_PolyMeshtype;
                                                    for (int i = 0; i < contact_mesh.size(); ++i)
                                                    {
                                                        shared_ptr<PolyMesh<double>> polyMesh = make_shared<PolyMesh<double>>();
                                                        ConvertOpenMeshToPolyMesh(contact_meshes[i], *polyMesh);
                                                        contact_meshes_PolyMeshtype.push_back(polyMesh);

                                                        // add to meshList for visualization
                                                        bool is_visible = false;
                                                        addMesh(vector{ polyMesh }, true, nullptr, is_visible, nullptr, false);
                                                    }
                                                }
                                                else
                                                {
                                                    ConstructPartGeometry(optimized_contact_model, colors, has_boundary, &render_elements);

                                                }
                                            }
                                            else
                                            {
                                                found_result = true;

                                                // compare minimize max angle and pick the min maximum angle one
                                                int choosen_index = -1;

                                                // randomly choose one
                                                //std::random_device rd;
                                                //std::mt19937 gen(rd());
                                                int seed_gen = 16;
                                                std::mt19937 gen(seed_gen);
                                                std::uniform_int_distribution<> dis(0, real_passed_contacts.size() - 1);
                                                choosen_index = dis(gen);
                                                //cout << "Randomly choose contact model index: " << choosen_index << endl;

                                                optimized_contact_model = real_passed_contacts[choosen_index];
                                                //cout << "Number of valid contact models found in key search: " << real_passed_contacts.size() << endl;
                                            }
                                        }
                                        else
                                        {
                                            found_result = true;

                                            optimized_contact_model = initial_contact_model;
                                        }

                                        if (found_result)
                                        {
                                            if (contactModel != nullptr)
                                            {
                                                delete contactModel;
                                                contactModel = nullptr;
                                            }
                                            contactModel = new ContactModel();
                                            *contactModel = optimized_contact_model;// output the optimized contact model
                                            ConstructPartGeometry(optimized_contact_model, colors, has_boundary, &render_elements);
                                        }
                                        auto t_finish_fabrication_validation = std::chrono::high_resolution_clock::now();
										std::chrono::duration<double> duration_initialization = t_finish_initialization - t_start;
                                        std::chrono::duration<double> duration_kinematic = t_finish_kinematic_search - t_finish_initialization;
										std::chrono::duration<double> duration_fabrication = t_finish_fabrication_validation - t_finish_kinematic_search;
                                        cout << "TIMERS: " << endl;
                                        cout << "   Total time: " << duration_initialization.count() + duration_kinematic.count() + duration_fabrication.count() << " seconds" << endl;
										cout << "   Initialization time: " << duration_initialization.count() << " seconds" << endl;
										cout << "   Kinematic search time: " << duration_kinematic.count() << " seconds" << endl;
										cout << "   Fabrication validation time: " << duration_fabrication.count() << " seconds" << endl;

                                        // // automatically save the optimization info
										// cout << "Saving result to temp folder..." << endl;
                                        // const std::filesystem::path temp_result_folder =
                                        //     std::filesystem::path(std::string(UNITTEST_DATAPATH)).parent_path() / "build" / "tmp" / "result";
                                        // const std::filesystem::path temp_result_data_folder = temp_result_folder / "data";
                                        // std::filesystem::create_directories(temp_result_data_folder);
										// OpenMesh::IO::write_mesh(baseSurfaceMesh, (temp_result_folder / "inscribe.obj").string());
										// OpenMesh::IO::write_mesh(globalShapeMesh, (temp_result_folder / "global_shape.obj").string());
                                        // SaveAssemblyModel(temp_result_data_folder.string());
										// // save the running time to a txt file
										// std::ofstream time_file;
										// time_file.open((temp_result_data_folder / "running_time.txt").string());
                                        // if (time_file.is_open())
                                        // {
										// 	time_file << "Total time (seconds): " << duration_initialization.count() + duration_kinematic.count() + duration_fabrication.count() << std::endl;
										// 	time_file << "Initialization time (seconds): " << duration_initialization.count() << std::endl;
										// 	time_file << "Kinematic search time (seconds): " << duration_kinematic.count() << std::endl;
										// 	time_file << "Fabrication validation time (seconds): " << duration_fabrication.count() << std::endl;
                                        // }
                                    }
                                }

                                myRender.DrawPartGraphOverlay(viewer, 0, partGraph);
                                myRender.DrawOverlay(viewer, 0, render_elements);// used for debugs
                                for (int iRender = 0; iRender < render_elements_other_mesh.size(); ++iRender)
                                {
                                    myRender.DrawOverlay(viewer, render_elements_other_mesh[iRender].second, render_elements_other_mesh[iRender].first);
                                }
                                modelID = 0;
                                modelColors.clear();
                                modelColors.push_back(C);
                                modelColors.push_back(C2);
                                modelColors.push_back(C3);
                                viewer.data_list[myRender.groundMeshNum + myRender.axesMeshNum + 1 + model_id].set_colors(C3);
                                //if (debug_visualize_remeshed_clusters)
                                //{
                                //    viewer.data_list[myRender.groundMeshNum + myRender.axesMeshNum + 1 + meshList.size() - 1].set_colors(C4);
                                //}
                            
                            }
                        }
                    }
                }

                if (ImGui::Button("Validate Motion:", ImVec2(button_width * 1.0, 0)))
                {
                    if (partMeshList.size() == partGraph.GetPartNum())
                    {
                        Eigen::VectorXd packed_velocity;
						ValidateTargetMotion(partMeshList, atboundary, partGraph, packed_velocity, target_motion_status_id);

						// set the solution velocity to the input velocity for visualization
                        const std::vector<Eigen::Vector3d>& part_velocity = *partGraph.GetPartVelocityPointer();
                        solution_velocity.traslation.clear();
                        solution_velocity.rotation.clear();
                        solution_velocity.center.clear();
                        for (int iPart = 0; iPart < partMeshList.size(); ++iPart)
                        {
                            Eigen::Vector3d translation;
                            Eigen::Vector3d rotation;
                            Eigen::Vector3d center;
                            translation = part_velocity[iPart];
                            rotation.setZero();
                            center.setZero();
                            solution_velocity.traslation.push_back(translation);
                            solution_velocity.rotation.push_back(rotation);
                            solution_velocity.center.push_back(center);
						}
                        

                    }
                    else
                    {
                        cout << "NOTE partMeshList.size() != partGraph.GetPartNum(), not validating target motion" << endl;
                    }
                }
                ImGui::SameLine(button_width * 1.2, p);
                static vector<string> target_motion_status{ "Unknown", "Not a solution", "Unique", "Nonunique" };
                ImGui::Text("%s", target_motion_status[target_motion_status_id].c_str());
                ImGui::Dummy(ImVec2(0.0f, 2.0f));

                if (ImGui::Button("Print Info", ImVec2(button_width * 1.2, 0)))
                {
                    if (program_mode != ProgramMode::Empty)
                    {
                        cout << endl << "==================================================================================" << endl;
                        cout << "Part Number =" << partMeshList.size() << endl;
                        cout << "Velocity Info:" << endl;
                        for (int i = 0; i < partMeshList.size(); i++)
                        {
                            std::cout << "part " << i << ": translation=" << setw(10) << left << solution_velocity.traslation[i].transpose() << ", rotation=" << setw(10) << left << solution_velocity.rotation[i].transpose() << std::endl;
                        }
                        cout << endl;
                        for (int i = 0; i < partMeshList.size(); i++)
                        {
                            std::cout << "part " << i << ": translation norm=" << setw(10) << left << solution_velocity.traslation[i].norm() << ", rotation norm=" << setw(10) << left << solution_velocity.rotation[i].norm() << std::endl;
                        }
                        cout << "==================================================================================" << endl << endl;

                    }
                }
            }

            ImGui::Dummy(ImVec2(0.0f, gap_between_controlGroups));

            ///////////////////////////////////////////////////////////////////////////
            //// Animation
            ///////////////////////////////////////////////////////////////////////////

            if (ImGui::CollapsingHeader("Animation", ImGuiTreeNodeFlags_DefaultOpen))
            {
                //// gap between the button group and head
                ImGui::Dummy(ImVec2(0.0f, 2.0f));

                ////////////////////////////////////////////////////////////////////
                //// model&shell&parts related
                //// buttons for model/shell IO/generate

                if (ImGui::Button("Start", ImVec2(button_width * 0.4, 0)))
                {
                    viewer.core().is_animating = true;
                    reverse_animation = false;
                }
                ImGui::SameLine(0, button_horizontalGap);

                if (ImGui::Button("Stop", ImVec2(button_width * 0.4, 0)))
                {
                    viewer.core().is_animating = false;
                }
                ImGui::SameLine(0, button_horizontalGap);

                if (ImGui::Button("Restart", ImVec2(button_width * 0.5, 0)))
                {
                    viewer.core().is_animating = true;
                    //is_restart = true;
                    reverse_animation = false;
                    frame = 0;
                }
                ImGui::SameLine(0, button_horizontalGap);

                if (ImGui::Button("Reverse", ImVec2(button_width * 0.5, 0)))
                {
                    viewer.core().is_animating = true;
                    reverse_animation = true;                  
                }
                ImGui::Dummy(ImVec2(0.0f, button_verticalGap));

                if (ImGui::SliderInt("Frame", &frame, 0, 5000))
                {
                    if (program_mode == ProgramMode::ReadPuzzle)
                    {
                        PuzzleVisualizer animate_it;
                        if (meshList_color.size() != meshList.size())
                        {
							cout << "!!!!!!!!!!!!!!ERROR!!!!!!!!!!!!!!:PuzzleVisualizer  meshList_color.size() != meshList.size()" << endl;
                        }
                        animate_it.Disassemble(frame, viewer, myRender, meshList, solution_velocity, true, &meshList_color, tolerance_velocity, &meshList_isNaiveTriangulation);
                    }
                    else if (program_mode == ProgramMode::InputModel)
                    {
						PuzzleVisualizer animate_it;

                        //if (frame != 0)
                        //{
                        //    animate_it.MovePartGraph(frame, partGraph, partGraphMoved, solution_velocity, true, tolerance_velocity);
                        //    myRender.DrawPartGraphOverlay(viewer, 0, partGraphMoved);
                        //}
                        //else
                        //{
                        //    myRender.DrawPartGraphOverlay(viewer, 0, partGraph);
                        //}
                        if (partMeshList_color.size() != partMeshList.size())
                        {
                            cout << "!!!!!!!!!!!!!!ERROR!!!!!!!!!!!!!!:PuzzleVisualizer  partMeshList_color.size() != partMeshList.size()" << endl;
                        }
                        animate_it.Disassemble(frame, viewer, myRender, partMeshList, solution_velocity, true, &partMeshList_color, tolerance_velocity);

					}
                    //cout << "speed is modified to " << AnimateSpeed << endl;
                }
                ImGui::Dummy(ImVec2(0.0f, button_verticalGap));

                if (ImGui::SliderInt("Animation Speed", &AnimateSpeed, 1, 20))
                {
                    //cout << "speed is modified to " << AnimateSpeed << endl;
                }
                ImGui::Dummy(ImVec2(0.0f, button_verticalGap));
            }

            ImGui::Dummy(ImVec2(0.0f, gap_between_controlGroups));

            ///////////////////////////////////////////////////////////////////////////
            //// Visualize Meshes
            ///////////////////////////////////////////////////////////////////////////

            //write libigl ui code to show and hide meshes and select meshes for operations
            if (ImGui::CollapsingHeader("Objects", ImGuiTreeNodeFlags_OpenOnArrow))
            {
                ImGui::Dummy(ImVec2(0.0f, 2.0f));
                ImGui::Text("Show/Hide");
                ImGui::Dummy(ImVec2(0.0f, 2.0f));
                if (ImGui::Checkbox("Ground", &visibleGround))
                {
                    myRender.ShowGround(viewer, visibleGround);
                }
                ImGui::SameLine(0, button_horizontalGap);
                if (ImGui::Checkbox("Axes", &visibleAxes))
                {
                    myRender.ShowGround(viewer, visibleAxes);
                }

                EnsureMeshPanelMetadata();
                for (int i = 0; i < meshList.size(); i++)
                {
                    if (!meshShowInPanel[i])
                        continue;

                    bool isVisible = visibleModelList[i];
                    const string label = meshDisplayNames[i] + "##mesh" + std::to_string(i);
                    if (ImGui::Checkbox(label.c_str(), &isVisible))
                    {
                        visibleModelList[i] = isVisible;
                        //cout << "Mesh" << i << " is " << (isVisible ? "visible" : "invisible") << endl;
                        myRender.ShowObjModel(viewer, i, visibleModelList[i]);
                    }
                }

                //select mesh by input id; 
                ImGui::Dummy(ImVec2(0.0f, 2.0f));
                if (selectedModelID >= 0 && selectedModelID < meshList.size() && !meshShowInPanel[selectedModelID])
                {
                    selectedModelID = -1;
                    myRender.ResetMeshColor(viewer);
                }

                string selected_mesh_label = "None";
                if (selectedModelID >= 0 && selectedModelID < meshList.size() && meshShowInPanel[selectedModelID])
                    selected_mesh_label = meshDisplayNames[selectedModelID];

                if (ImGui::BeginCombo("Select Object", selected_mesh_label.c_str()))
                {
                    const bool none_selected = selectedModelID < 0 ||
                        selectedModelID >= meshList.size() ||
                        !meshShowInPanel[selectedModelID];
                    if (ImGui::Selectable("None", none_selected))
                    {
                        selectedModelID = -1;
                        myRender.ResetMeshColor(viewer);
                    }
                    if (none_selected)
                        ImGui::SetItemDefaultFocus();

                    for (int i = 0; i < meshList.size(); ++i)
                    {
                        if (!meshShowInPanel[i])
                            continue;

                        const bool is_selected = selectedModelID == i;
                        const string select_label = meshDisplayNames[i] + "##selectmesh" + std::to_string(i);
                        if (ImGui::Selectable(select_label.c_str(), is_selected))
                        {
                            selectedModelID = i;
                            myRender.SelectMesh(viewer, selectedModelID);
                        }
                        if (is_selected)
                            ImGui::SetItemDefaultFocus();
                    }
                    ImGui::EndCombo();
                }
            }

            ///////////////////////////////////////////////////////////////////////////
            //// Experiments
            ///////////////////////////////////////////////////////////////////////////
            if (ImGui::CollapsingHeader("Experiments", ImGuiTreeNodeFlags_OpenOnArrow))
            {
                if (ImGui::Button("Test Space Partition", ImVec2(button_width * 1.8, 0)))
                {
                    program_mode = ProgramMode::InputModel;

                    cout << "use model id = 0 for test" << endl;
                    OpenPolyMesh open_poly_mesh;
                    ConvertPolyMeshToOpenMesh(*meshList[0], open_poly_mesh);
                    // space partition
                    if (partGraph.GetPartNum() == 0)
                    {
                        cout << "partGraph is empty, please compute partGraph first" << endl;
                    }
                    else
                    {
                        // ==================================================================================================================================
                        // initialization
                        // ================================================================================================================================
                        int num_part = partGraph.GetPartNum();
                        vector<FaceCluster::ClusterInfo> face_clusters_distributed;
                        RenderElements render_elements;
                        vector<pair<RenderElements, int>> render_elements_other_mesh;// (overlay, and mesh id)

                        // paint faces
                        vector<Eigen::RowVector3d> colors(num_part);
                        for (int iPart = 0; iPart < num_part; iPart++)
                        {
                            tinycolormap::Color color = tinycolormap::GetTurboColor(1.0 - double(iPart) / double(num_part));
                            colors[iPart] = Eigen::RowVector3d(color.r(), color.g(), color.b());
                        }

                        int model_id = 0;
                        Eigen::Vector3d plane_center(0, 0, 0); // default center is origin

                        MatrixXd C; MatrixXd C2; MatrixXd C3;

                        // notice that this also modify the partGraph topology inside
                        ComputeSpacePartition(open_poly_mesh, model_id, face_clusters_distributed, render_elements, render_elements_other_mesh,
                            C, C2, C3, colors, plane_center);

                        // visualize the contact that is below min_contact_edge_lenght

                        PartGraph partGraph_drop = partGraph;// make a copy to keep the original one
                        //double min_contact_edge_length = 0.0;// set as 0.0 to disable dropping
                        int min_num_contact_edges = 0;// set as 0 to disable dropping
                        if (min_num_contact_edges > 0 || min_contact_edge_length > 0.0)
                        {
                            // compute contact edge info
                            vector<vector<int>> part_faces_temp(num_part);
                            for (int iCluster = 0; iCluster < face_clusters_distributed.size(); ++iCluster)
                            {
                                const FaceCluster::ClusterInfo& cluster = face_clusters_distributed[iCluster];
                                int space_id = cluster.space_ids_[0];
                                part_faces_temp[space_id] = cluster.face_ids_[0];
                            }
                            BaseSurface base_surface_temp(open_poly_mesh);
                            ShellAssembly shell_assembly_temp(&base_surface_temp);
                            shell_assembly_temp.SetParts(part_faces_temp);

                            const std::vector<Eigen::Vector2i>* contact_edge_id = partGraph_drop.GetContactEdgesPointer();
                            const vector<ShellAssembly::EdgeInfo>* contact_edge_info = shell_assembly_temp.GetEdgeInfo();

                            if (min_num_contact_edges > 0)
                            {
                                vector<int> contact_edge_number(contact_edge_id->size(), 0);
                                for (int iEdge = 0; iEdge < contact_edge_info->size(); ++iEdge)
                                {
                                    int part1 = contact_edge_info->at(iEdge).part1_id_;
                                    int part2 = contact_edge_info->at(iEdge).part2_id_;
                                    if (part1 != -1 && part2 != -1)
                                    {
                                        // find the index of this edge in contact_edge_id
                                        int smaller_id = std::min(part1, part2);
                                        int larger_id = std::max(part1, part2);
                                        for (int iContact = 0; iContact < contact_edge_id->size(); ++iContact)
                                        {
                                            if ((contact_edge_id->at(iContact)[0] == smaller_id && contact_edge_id->at(iContact)[1] == larger_id))
                                            {
                                                contact_edge_number[iContact] += 1;
                                                break;
                                            }
                                        }
                                    }
                                }

                                std::vector<Eigen::Vector2i> contact_edge_id_dropped;
                                for (int iContact = 0; iContact < contact_edge_id->size(); ++iContact)
                                {
                                    if (contact_edge_number[iContact] > min_num_contact_edges)
                                    {
                                        contact_edge_id_dropped.push_back(contact_edge_id->at(iContact));
                                    }
                                }
                                partGraph_drop.SetContactEdges(contact_edge_id_dropped);

                            }
                            else
                            {
                                vector<double> contact_edge_length(contact_edge_id->size(), 0.0);
                                for (int iEdge = 0; iEdge < contact_edge_info->size(); ++iEdge)
                                {
                                    int part1 = contact_edge_info->at(iEdge).part1_id_;
                                    int part2 = contact_edge_info->at(iEdge).part2_id_;
                                    if (part1 != -1 && part2 != -1)
                                    {
                                        // find the index of this edge in contact_edge_id
                                        int smaller_id = std::min(part1, part2);
                                        int larger_id = std::max(part1, part2);
                                        for (int iContact = 0; iContact < contact_edge_id->size(); ++iContact)
                                        {
                                            if ((contact_edge_id->at(iContact)[0] == smaller_id && contact_edge_id->at(iContact)[1] == larger_id))
                                            {
                                                contact_edge_length[iContact] += shell_assembly_temp.GetEdgeLength(iEdge);
                                                break;
                                            }
                                        }

                                    }
                                }

                                std::vector<Eigen::Vector2i> contact_edge_id_dropped;
                                for (int iContact = 0; iContact < contact_edge_id->size(); ++iContact)
                                {
                                    if (contact_edge_length[iContact] >= min_contact_edge_length)
                                    {
                                        contact_edge_id_dropped.push_back(contact_edge_id->at(iContact));
                                    }
                                }
                                partGraph_drop.SetContactEdges(contact_edge_id_dropped);
                            }
                        }

                        vector<array<int, 2>> all_contact_pairs;// key contact pairs set as all the contact edges in partGraph_drop
                        const std::vector<Eigen::Vector2i>& all_contact_edges = *partGraph.GetContactEdgesPointer();
                        all_contact_pairs.resize(all_contact_edges.size());
                        for (int i = 0; i < all_contact_edges.size(); ++i)
                        {
                            all_contact_pairs[i] = { all_contact_edges[i][0], all_contact_edges[i][1] };
                            // make sure the order is from low to high
                            if (all_contact_pairs[i][0] > all_contact_pairs[i][1])
                            {
                                std::swap(all_contact_pairs[i][0], all_contact_pairs[i][1]);
                            }
                        }
                        vector<array<int, 2>> key_contact_pairs;// key contact pairs set as all the contact edges in partGraph_drop
                        const std::vector<Eigen::Vector2i>& contact_edges_drop = *partGraph_drop.GetContactEdgesPointer();
                        key_contact_pairs.resize(contact_edges_drop.size());
                        for (int i = 0; i < contact_edges_drop.size(); ++i)
                        {
                            key_contact_pairs[i] = { contact_edges_drop[i][0], contact_edges_drop[i][1] };
                            // make sure the order is from low to high
                            if (key_contact_pairs[i][0] > key_contact_pairs[i][1])
                            {
                                std::swap(key_contact_pairs[i][0], key_contact_pairs[i][1]);
                            }
                        }
                        for (int iContact = 0; iContact < all_contact_pairs.size(); ++iContact)
                        {
                            const array<int, 2>& contact_pair = all_contact_pairs[iContact];
                            int part_id1 = contact_pair[0];
                            int part_id2 = contact_pair[1];
                            int smaller_part_id = std::min(part_id1, part_id2);
                            int larger_part_id = std::max(part_id1, part_id2);
                            // this would be easier
                            assert(smaller_part_id == part_id1);
                            assert(larger_part_id == part_id2);

                            // check if this contact pair in key_contact_pairs
                            std::array<int, 2> normalized_pair = { smaller_part_id, larger_part_id };
                            bool present = std::find(key_contact_pairs.begin(), key_contact_pairs.end(), normalized_pair) != key_contact_pairs.end();
                            if (!present)
                            {
                                // pair not found render this drop one
                                SurfaceContactInfo find_contact_edges(open_poly_mesh, face_clusters_distributed);
                                SurfaceContactInfo::ContactInfo contact_info;
                                find_contact_edges.FindPairContactInfo(1, smaller_part_id, larger_part_id, contact_info);
                                vector<OpenMesh::HalfedgeHandle> contact_edges = contact_info.contact_edges;

                                for (int iEdge = 0; iEdge < contact_edges.size(); ++iEdge)
                                {
                                    OpenMesh::HalfedgeHandle hed = contact_edges[iEdge];
                                    // Get the vertex handles at both ends of the halfedge
                                    OpenMesh::VertexHandle vh_from = open_poly_mesh.from_vertex_handle(hed);
                                    OpenMesh::VertexHandle vh_to = open_poly_mesh.to_vertex_handle(hed);
                                    // Get the actual 3D points
                                    OpenPolyMesh::Point endpoint0 = open_poly_mesh.point(vh_from);
                                    OpenPolyMesh::Point endpoint1 = open_poly_mesh.point(vh_to);
                                    render_elements.AddEdge(Eigen::Vector3d(endpoint0[0], endpoint0[1], endpoint0[2]),
                                        Eigen::Vector3d(endpoint1[0], endpoint1[1], endpoint1[2]),
										Eigen::Vector3d(1, 0, 0)); // red for dropped contact edges
                                }
                            }

    

                        }
                        myRender.DrawPartGraphOverlay(viewer, 0, partGraph);
                        myRender.DrawOverlay(viewer, 0, render_elements);// used for debugs
                        modelID = 0;
                        modelColors.clear();
                        modelColors.push_back(C);
                        modelColors.push_back(C2);
                        modelColors.push_back(C3);
                        viewer.data_list[myRender.groundMeshNum + myRender.axesMeshNum + 1 + model_id].set_colors(C3);
                    }
                }

                ImGui::Text("Geometry Construction Parameters");
                ImGui::PushItemWidth(button_width * 0.35); // width in pixels
                ImGui::InputDouble("DropContact", &min_contact_edge_length); ImGui::SameLine();
				ImGui::InputDouble("ThinE      ", &thin_edge_threshold);
                ImGui::InputDouble("MaxOffset  ", &construction_max_offset); ImGui::SameLine();
                ImGui::InputDouble("CropRadius ", &crop_sphere_radius);
				ImGui::InputDouble("WCenVar    ", &weight_variance); ImGui::SameLine();
				ImGui::InputDouble("WMaxAng    ", &weight_max_angle);
				ImGui::InputDouble("WCenMinDis ", &weight_min_distance);
                ImGui::PopItemWidth();

                ImGui::Dummy(ImVec2(0.0f, 2.0f));
                ImGui::Text("General Key Search Parameters");
                ImGui::PushItemWidth(button_width * 0.5); // width in pixels
                ImGui::InputDouble("ju0", &junction_u_bound[0]); ImGui::SameLine();  ImGui::InputDouble("ju1", &junction_u_bound[1]);
                ImGui::InputDouble("jv0", &junction_v_bound[0]); ImGui::SameLine();  ImGui::InputDouble("jv1", &junction_v_bound[1]);
                ImGui::InputDouble("jw0", &junction_w_bound[0]); ImGui::SameLine();  ImGui::InputDouble("jw1", &junction_w_bound[1]);
                ImGui::InputDouble("kt0", &key_t_bound[0]); ImGui::SameLine();  ImGui::InputDouble("kt1", &key_t_bound[1]);
                ImGui::InputDouble("kc0", &key_center_offset_up_down_bound[0]); ImGui::SameLine();  ImGui::InputDouble("kc1", &key_center_offset_up_down_bound[1]);
                ImGui::InputDouble("ka0", &key_angle_bound[0]); ImGui::SameLine();  ImGui::InputDouble("ka1", &key_angle_bound[1]);
                ImGui::InputDouble("Key square l_down", &offset_distance_experiment, 0, 0, "%g");
                ImGui::PopItemWidth();

                ImGui::Dummy(ImVec2(0.0f, 2.0f));
                ImGui::Text("Tolerance");
                ImGui::InputDouble("LP solver", &lp_tolerance, 0, 0, "%g");
                ImGui::InputDouble("equation t=0", &tolerance_t, 0, 0, "%g");
                ImGui::InputDouble("velocity norm=0", &tolerance_velocity, 0, 0, "%g");
                ImGui::InputDouble("rank solver", &rank_tolerance, 0, 0, "%g");
                //ImGui::InputDouble("equal UniqueTest", &tolerance_equal, 0, 0, "%g");

                ImGui::Dummy(ImVec2(0.0f, 2.0f));
            }

            ImGui::Dummy(ImVec2(0.0f, gap_between_controlGroups));
        };
        ////////////////////////////////////////////////////////////////////////////////////// 

    viewer.plugins.push_back(&menu);
    viewer.data().face_based = true;
    viewer.core().background_color.setConstant(1.0f);
}

void resetStatus()
{
    solution_velocity = VelocityData();
    target_motion_status_id = 0;
    fixed_part = 0;
    selectedModelID = -1;
    partGraph.Clear();
    partGraphMoved.Clear();


}
