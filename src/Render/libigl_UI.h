#ifndef INTERLOCKSHELL_LIBIGL_UI_H
#define INTERLOCKSHELL_LIBIGL_UI_H

//#include <igl/opengl/glfw/Viewer.h>
namespace igl
{namespace opengl
    {namespace glfw {
            class Viewer;
        }}}

enum class ProgramMode { Empty, ReadPuzzle, InputModel };// ReadPuzzle: read puzzle from file(no assembly model raw data); InputModel: input model for creating puzzle


//// manage all UI here
void setViewerUI(igl::opengl::glfw::Viewer &viewer);
void resetStatus();
//void cloneMeshlist()

#endif //INTERLOCKSHELL_LIBIGL_UI_H