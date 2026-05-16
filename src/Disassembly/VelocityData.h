#pragma once
#include <vector>
#include <Eigen/Core>
typedef Eigen::Matrix<double, 3, 1> Vector3d;
typedef std::vector<Vector3d, Eigen::aligned_allocator<Vector3d>> stdvec_Vector3d;

struct VelocityData {
    stdvec_Vector3d traslation;  // translation velocity
    stdvec_Vector3d rotation;    // rotation velocity
    stdvec_Vector3d center;      // rotational center
};
