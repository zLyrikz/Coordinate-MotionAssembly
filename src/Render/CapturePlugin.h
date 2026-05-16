#include <cstdint>
#include <memory>
#include <string>
#include <thread>

#include <igl/opengl/glfw/Viewer.h>
#include <igl/opengl/glfw/ViewerPlugin.h>
#include <igl/png/writePNG.h>


// check https://github.com/libigl/libigl/issues/862
class CapturePlugin : public igl::opengl::glfw::ViewerPlugin {
public:
  CapturePlugin() { plugin_name = "capture"; }

  bool post_draw() override {
    if (!capturing) {
      return false;
    }

    const int width  = viewer->core().viewport(2);
    const int height = viewer->core().viewport(3);

    std::unique_ptr<GLubyte[]> pixels(new GLubyte[width * height * 4]);

    glReadPixels(0, 0, width, height, GL_RGBA, GL_UNSIGNED_BYTE, pixels.get());

    std::string path = pathPrefix + std::to_string(captureIdx++) + ".png";
    std::thread{ writePNG, path, std::move(pixels), width, height }.detach();

    return false;
  }

  // one time capture
  void capture(std::string capturePath)
  {
      const int width = viewer->core().viewport(2);
      const int height = viewer->core().viewport(3);

      std::unique_ptr<GLubyte[]> pixels(new GLubyte[width * height * 4]);

      glReadPixels(0, 0, width, height, GL_RGBA, GL_UNSIGNED_BYTE, pixels.get());

      std::string path = capturePath + ".png";
      std::thread{ writePNG, path, std::move(pixels), width, height }.detach();
  }

  // for animation capture
  void startCapture(std::string capturePath) {
    pathPrefix = capturePath;
    captureIdx = 0;
    capturing  = true;
  }

  void stopCapture() { capturing = false; }

  bool isCapturing() const { return capturing; }

private:
  static void writePNG(std::string path, std::unique_ptr<GLubyte[]> pixels, int width, int height) {
    igl::stbi_write_png(path.c_str(), width, height, 4, pixels.get() + width * (height - 1) * 4, -width * 4);
  };

  std::string pathPrefix;
  int64_t     captureIdx;
  bool        capturing = false;
};
