#include <igl/opengl/glfw/imgui/ImGuiMenu.h>
#include "Disassembly/ContactGraph.h"
#include "Disassembly/VelocityData.h"
#include "Modeling/PartGraph.h"
#include "Utility/HelpTypedef.h"
#include "Render/libigl_Render.h"
#include "Render/libigl_UI.h"
#include "Render/PuzzleVisualizer.h"
#include "Render/CapturePlugin.h"
using Eigen::RowVector4f;
using std::cout;
using std::endl;
///////////////////////////////////////////////////////////////
// Global Variables
///////////////////////////////////////////////////////////////

// the viewer
iglViewer viewer;

// a menu plugin
igl::opengl::glfw::imgui::ImGuiMenu menu;

int windowWidth;
int windowHeight;
static bool isFirstCall;

bool visibleAxes;
bool visibleGround;

bool visibleObjModel;
vector<bool> visibleModelList;
int selectedModelID;

libigl_Render myRender;

int frame;
bool reverse_animation;

ProgramMode program_mode;

//input
PartGraph partGraph;
PartGraph partGraphMoved;

int PartIdToMoveCenter;// part id to be moved
int PartIdToChangeVelocity;// part id to be Change
bool onePressed;// keydown '1' pressed
bool twoPressed;// keydown '2' pressed
bool threePressed;// keydown '3' pressed
bool mouseDragging;
//std::atomic<bool> QPressed;// keydown 'Q' pressed
//std::atomic<bool> WPressed;// keydown 'Q' pressed

vector<int> NumKey;
vector<vector<bool>> KeyOrientation;
ContactModel* contactModel;

// test
//string testPuzzleFolder;
//shared_ptr<ContactGraph<double>> contact_graph;
vector<shared_ptr<PolyMesh<double>>> meshList;// this stores all meshes, including original mesh and decomposed parts, for visualization
vector<Eigen::RowVector3d> meshList_color;// original color of each mesh, used for visualization
vector<bool> meshList_isNaiveTriangulation; // whether the mesh is naive triangulated, used for visualization
vector<shared_ptr<PolyMesh<double>>> partMeshList;// this stores decomposed parts only (used for test)
vector<Eigen::RowVector3d> partMeshList_color;// original color of each mesh, used for visualization
vector<shared_ptr<PolyMesh<double>>> fabricatePartList;
VelocityData solution_velocity;
double tolerance_velocity;// regard translation or rotation velocity as 0 if norm less than this value

// animation
int AnimateSpeed;
//bool is_restart;

CapturePlugin captureScreen;

// experiment
int modelID = 0;
int colorID = 0; // color id for the model, used for visualization
vector<MatrixXd> modelColors; // different colors for one model, used for visualization


//Surface mySurface;
//TilePattern myTilePattern;
//BaseSurface myBaseSurface(&mySurface, &myTilePattern);
//ShellStructure myShellStructure(&myBaseSurface);
//SurfaceOptimizer mySurfaceOptimizer(&myBaseSurface, &myShellStructure);
//CuttingPlaneOptimizer myCuttingPlaneOptimizer(&myBaseSurface);

///////////////////////////////////////////////////////////////
// Function Declarations
///////////////////////////////////////////////////////////////

void InitSetting();
void InitViewer();


///=========================================================================================///
///                                       Initialization
///=========================================================================================///

void InitSetting()
{
    windowWidth = 1600;
    windowHeight = 1000;

    isFirstCall = true;

    visibleAxes = false;
    visibleGround = false;
    //visibleAxes = true;
    //visibleGround = true;
    visibleObjModel = true;

    //isPlanarization = true;
    //isSetSimilarity = true;

    //isSavePrintingFiles = false;

    //is_restart = false;
    frame = 0;
    AnimateSpeed = 1;
    reverse_animation = false;
    tolerance_velocity = 1e-5;
    program_mode = ProgramMode::Empty;
    selectedModelID = -1;

    PartIdToMoveCenter = -1;
    PartIdToChangeVelocity = -1;

	contactModel = nullptr;

    onePressed = false;
    twoPressed = false;
    threePressed = false;
    mouseDragging = false;
    //QPressed = false;
    //WPressed = false;
}

void InitViewer()
{
    ///set animation
    viewer.core().animation_max_fps = 45.;
    viewer.core().is_animating = false;
    viewer.core().background_color = RowVector4f(1, 1, 1, 0);
    viewer.core().set_rotation_type(igl::opengl::ViewerCore::ROTATION_TYPE_TRACKBALL); // For Trackball rotation setting
}




///=========================================================================================///
///                                       Interaction
///=========================================================================================///

bool key_down(iglViewer& Viewer, unsigned char key, int modifier)
{
    if (key == ' ')
    {
        Viewer.core().is_animating = !Viewer.core().is_animating;
    }
    {
        if (key == '1')
        {
            onePressed = true;
            return true;
        }
        else if (key == '2')
        {
            twoPressed = true;
            return true;
        }
        else if (key == '3')
        {
            threePressed = true;
            return true;
        }
        else if (key == '[')
        {
            partGraph.ScalePartVelocity(PartIdToChangeVelocity, -0.03); 
            myRender.DrawPartGraphOverlay(viewer, 0, partGraph);

            return true;
        }
        else if (key == ']')
        {
            partGraph.ScalePartVelocity(PartIdToChangeVelocity, 0.03); 
            myRender.DrawPartGraphOverlay(viewer, 0, partGraph);

            return true;
        }
    }
    if (key == ',')
    {
        viewer.core().camera_dnear -= 0.1;
        return true;
    }
    else if (key == '.')
    {
        viewer.core().camera_dnear += 0.1;
        return true;
    }
    //cout << "Press '.' to cut object more(push near cutting plane away from camera.)" << endl <<
    //    "Press ',' to cut object less (pull near cutting plane closer to camera.)" <<endl;

    if (key == '4')
    {
        if (modelColors.size() > 0 && 
			modelID >= 0)
        {
            colorID++;
            colorID = colorID % modelColors.size();
            viewer.data_list[myRender.groundMeshNum + myRender.axesMeshNum + 1 + modelID].set_colors(modelColors[colorID]);
			cout << "Change color to " << colorID << endl;
        }
        else
        {
			cout << "No model loaded or no color defined for the model." << endl;
        }
        return true;
    }
    return false;
}

bool key_up(igl::opengl::glfw::Viewer& viewer, unsigned char key, int modifiers) {
    if (key == '1')
    {
        onePressed = false;
        return true;
    }
    if (key == '2')
    {
        twoPressed = false;
        return true;
    }
    if (key == '3')
    {
        threePressed = false;
        return true;
    }
    return false;
}

bool mouse_down_callback(igl::opengl::glfw::Viewer& viewer, int button, int modifier) {
    //[1] modifiy input part graph
    if (button == GLFW_MOUSE_BUTTON_LEFT) {
        mouseDragging = true;
    }

    return false;
}

bool mouse_up_callback(igl::opengl::glfw::Viewer& viewer, int button, int modifier) {
    if (button == GLFW_MOUSE_BUTTON_LEFT) {
        mouseDragging = false;
    }
    return false;
}

bool mouse_move_callback(igl::opengl::glfw::Viewer& viewer, int mouse_x, int mouse_y) {
    if ((onePressed || twoPressed || threePressed) && mouseDragging) 
    {
        int axis = 0;
        if (onePressed)
        {
			axis = 0;
		}
        else if (twoPressed)
        {
            axis = 1;
        }
        else if (threePressed)
        {
            axis = 2;
        }

        if (PartIdToMoveCenter >= 0)
        {
            //translation
            Eigen::Vector3d diff(0, 0, 0);
            diff[axis] = 0.0002 * (viewer.current_mouse_x - viewer.down_mouse_x);
            partGraph.MovePartCenter(PartIdToMoveCenter, diff);
            myRender.DrawPartGraphOverlay(viewer, 0, partGraph);// why doesn't the label move with the part????
            return true;
        }
        else if (PartIdToChangeVelocity >= 0)
        {
            //rotation
            double angle = 0.0004 * (viewer.current_mouse_x - viewer.down_mouse_x);
            partGraph.RotatePartVelocity(PartIdToChangeVelocity, axis, angle);
            myRender.DrawPartGraphOverlay(viewer, 0, partGraph);// why doesn't the label move with the part????
            return true;
        }
    }
    return false;
}

///=========================================================================================///
///                                       Main Function
///=========================================================================================///

int main(int argc, char* argv[])
{
    setViewerUI(viewer);

    InitViewer();

    InitSetting();

    myRender.RenderScene(viewer);

    viewer.callback_key_down = &key_down;
    viewer.callback_key_up = &key_up;

    viewer.callback_mouse_down = mouse_down_callback;
    viewer.callback_mouse_up = mouse_up_callback;
    viewer.callback_mouse_move = mouse_move_callback;

    viewer.callback_pre_draw =
        [&](igl::opengl::glfw::Viewer&)
        {
            myRender.ShowGround(viewer, visibleGround);
            myRender.ShowAxes(viewer, visibleAxes);

            //myRender.ShowObjModel(viewer, visibleObjModel);
            //myRender.ShowTexture(viewer, visibleObjTexture);
            //myRender.ShowRemeshingModel(viewer, visibleObjRemeshingModel);

            if (viewer.core().is_animating)
            {
                if (reverse_animation)
                {
                    if (frame >= AnimateSpeed)
                    {
                        frame -= AnimateSpeed;
                    }
                    else
                    {
                        frame = 0;
                    }

                    if (frame == 0)
                    {
                        reverse_animation = false;
                        viewer.core().is_animating = false;
                    }
                }
                else
                {
                    int max_frame_check = INT_MAX - AnimateSpeed;
                    if (frame < max_frame_check)
                    {
                        frame += AnimateSpeed;
                    }
                }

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

     //               if (frame != 0)
     //               {
     //                   animate_it.MovePartGraph(frame, partGraph, partGraphMoved, solution_velocity, true, tolerance_velocity);
     //                   myRender.DrawPartGraphOverlay(viewer, 0, partGraphMoved);
     //               }
     //               else
     //               {
					//	myRender.DrawPartGraphOverlay(viewer, 0, partGraph);
					//}
                    if (partMeshList_color.size() != partMeshList.size())
                    {
                        cout << "!!!!!!!!!!!!!!ERROR!!!!!!!!!!!!!!:PuzzleVisualizer  partMeshList_color.size() != partMeshList.size()" << endl;
                    }
                    animate_it.Disassemble(frame, viewer, myRender, partMeshList, solution_velocity, true, &partMeshList_color, tolerance_velocity);

                }
            }


            if (isFirstCall)
            {
                myRender.SetCamera(viewer, 0.1, Vector3f(-20, 20, 20));
                //myRender.SetCamera(viewer, 0.1, Vector3f(-10, 10, 10));
                isFirstCall = false;
            }


            return 0;
        };

    viewer.launch(true, false, "Non-sequential Assembly", windowWidth, windowHeight);

    if (contactModel != nullptr) {
        delete contactModel;
        contactModel = nullptr;
	}

    return 1;
}








