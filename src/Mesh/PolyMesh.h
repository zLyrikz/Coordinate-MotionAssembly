///////////////////////////////////////////////////////////////
//
// Mesh.h
//
//   Polygonal Mesh
//
// by Peng SONG ( songpenghit@gmail.com )
// 
// 09/Jan/2018
//
//
///////////////////////////////////////////////////////////////


#ifndef _POLY_MESH_H
#define _POLY_MESH_H


#include "Polygon.h"

#include "Utility/PolyPolyBoolean.h"
#include "Utility/GeometricPrimitives.h"
//#include "Utility/TopoObject.h"
#include <Eigen/Dense>
#include <nlohmann/json.hpp>

using Eigen::Matrix;

template<typename Scalar>
class PolyMesh
{
public:

    using pPolygon = shared_ptr<_Polygon<Scalar>> ;

    using wpPolygon = weak_ptr<_Polygon<Scalar>> ;

    using pTriangle = shared_ptr<Triangle<Scalar>> ;

    typedef Matrix<Scalar, 3, 1> Vector3;

    typedef Matrix<Scalar, 2, 1> Vector2;

    typedef shared_ptr<VPoint<Scalar>> pVertex;

    typedef shared_ptr<VTex<Scalar>> pVTex;

    typedef Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> MatrixX;

    typedef Matrix<int, Eigen::Dynamic, Eigen::Dynamic> MatrixXi;

public:

    struct sort_vertex
    {
        Vector3 pos;
        int vID;
        double eps;
        shared_ptr<VPoint<Scalar>> ptr;
    };

    struct sort_vertex_compare
    {
        bool operator()(const sort_vertex& A, const sort_vertex& B) const
        {
            double eps = A.eps / 2;

            if (A.pos[0] - B.pos[0] < -eps)
                return true;
            if (A.pos[0] - B.pos[0] > eps)
                return false;

            if (A.pos[1] - B.pos[1] < -eps)
                return true;
            if (A.pos[1] - B.pos[1] > eps)
                return false;

            if (A.pos[2] - B.pos[2] < -eps)
                return true;
            if (A.pos[2] - B.pos[2] > eps)
                return false;

            return false;
        }
    };

public:

    //Storage
	vector<pPolygon> polyList;           // Faces of polygonal mesh

    bool texturedModel;                  // Whether this mesh has texture

public:

	//Computed

    vector<pVertex> vertexList;          // Vertex Position of polygonal mesh

    vector<pVTex> textureList;               // Texture Coordinate

    vector<pPolygon> merged_polyList_;   // Merged co-planar Faces of polygonal mesh
    vector<vector<pPolygon>> coplanar_face_groups_; // co-planar Faces of polygonal mesh

public:
    
    PolyMesh(){
        clear();
    }

    PolyMesh(const PolyMesh &_mesh);

	~PolyMesh();


/***********************************************
 *             modify mesh operation           *
 ***********************************************/

public:

    void clear();

    void update(){
        removeDuplicatedVertices();
        computeTextureList();
    }

    std::pair<Matrix<Scalar, 3, 1>, Scalar> normalize();

    void fromEigenMesh(const MatrixX &V, const MatrixX &T, const MatrixXi &F);
    void from2DXyPolygon(const vector<Vector2>& _V, double _thickness = 1.0);// 2D polygon, z=0, add thickness to form a 3D mesh
	void from2DXyPolygon_Degenerate(const vector<Vector2>& _V);// 2D polygon, z=0, degenerate means we do not add thickness, the mesh faces degenrate to lines connecting the vertices
    void OffsetAlongZ(double _thickness = 1.0);// for 2d mesh in xoy plane, we offset the mesh along z axis

    void setPolyLists(vector<pPolygon> _polyList);

    /*!
     * \brief: parse from json file
     * \param mesh_json: json object of the mesh
     * \return: whether read the json object successfully
     */

    bool parse(const nlohmann::json &mesh_json);

    // Read OBJ File
    /*!
     * \brief: Read OBJ File (from file)
     * \param fileName: filename of an input file
     * \param normalized: scale the mode into [-1, 1] x [-1, 1] x [-1, 1] box;
     */
    bool readOBJModel(const char *fileName, bool normalized);
    
    /*!
     * \brief: Read OBJ File (from matrix)
     * \param V: vertice's position arrary
     * \param TC: vertex texture coordinates array
     * \param F: face index (tri or polygon)
     * \param FTC: texture face index (tri or polygon)
     * \param normalized: scale the mode into [-1, 1] x [-1, 1] x [-1, 1] box;
     */
    bool readOBJModel(const vector<vector<double>> &V, const vector<vector<double>> &TC, const vector<vector<int>> &F, const vector<vector<int>> &FTC, bool normalized);

    void removeDuplicatedVertices(double eps = FLOAT_ERROR_LARGE);

    // find boundary edges of each face, do not really merge them
    void mergeFaces(vector<vector<pPolygon>>& _coplanar_groups, double eps = 1e-3);
    // compute merged copalnar face, do not really merge them, we save them in merged_Polylist 
    void mergeFaces(double eps = 1e-3);

    // translate face and its coplanar faces parallel to its normal by move its vertices along the adjacent edge outside of the face
    // note: mergeFaces() should be called before this function
    void MoveCoplanarFaces(int _face_id, double _distance);

    // Update vertexList and textureList

    void computeVertexList();

    void computeTextureList();

    // Transform Mesh
    void translateMesh(Vector3 move);

    void scaleMesh(Vector3 scale);

    void rotateMesh(Vector3 rotCenter, Vector3 rotAxis, Scalar rotAngle);

public:
/***********************************************
 *             read only mesh operation        *
 ***********************************************/

	void print() const;

    vector<Vector3> getVertices() const{
        vector<Vector3> pointLists;
        for(pVertex vertex: vertexList){
            pointLists.push_back(vertex->pos);
        }
        return pointLists;
    }

    shared_ptr<PolyMesh<Scalar>> getTextureMesh() const;

    //Save OBJ File
    void writeOBJModel(const char *objFileName, bool triangulate = false) const;

    nlohmann::json dump() const;

    //Topology Information
    //Build Vertex-Face Adjacency: It creates a list vertexFaces where each entry corresponds to a vertex and contains a list of polygons (faces) that share that vertex.
    void getVertexFaceAdjacency(vector<vector<wpPolygon>>& _vertexFaces) const;
    void getVertexFaceAdjacency(vector<vector<wpPolygon>>& _vertexFaces, const vector<pPolygon>& _polyList) const;
    int findVertexLocalID(pVertex vertex, pPolygon poly) const;
    void findAdjacentVertex(pVertex vertex, pPolygon poly, pVertex& adajcent_vertex_left, pVertex& adajcent_vertex_right) const;
    //void groupCoplanarFaces(vector<vector<pPolygon>>& _coplanar_groups, double _eps = 1e-3) const;// mostly copied from void mergeFaces(double eps = 1e-3);
    bool isVertexAdjacent(pVertex vertex1, pVertex vertex2) const;
	int findVertexGlobalID(pVertex vertex) const;

    //convert to triangle mesh
    void convertToTriMeshNaive(vector<pTriangle>& triList) const;
    void convertToTriMesh(vector<pTriangle>& triList) const;
    void convertToTriMesh(PolyMesh<Scalar>& _tri_mesh, bool _is_naive_triangulation = false) const;

    //convert to Eigen triangle mesh
    void convertPosToEigenMeshNaive(MatrixX& V, MatrixXi& F, Eigen::VectorXi& C) const;
    void convertPosToEigenMesh(MatrixX& V, MatrixXi& F, Eigen::VectorXi& C) const;

    void convertTexToEigenMesh(MatrixX &V, MatrixXi &F, Eigen::VectorXi &C);

    void convertPosTexToEigenMesh(MatrixX &V, MatrixX &T, MatrixXi &F);

    // Auxiliary Data Computation
    Box<Scalar> bbox() const;

    Box<Scalar> texBBox() const;

    Vector3 centroid() const;

    Scalar volume() const;

    Vector3 lowestPt() const;

    size_t size(){return polyList.size();}

    vector<Line<Scalar>> getWireFrame() const ;

private:

    Scalar computeVolume(vector<pTriangle> triList) const;

    Vector3 computeCentroid(vector<pTriangle> triList) const;

    Vector3 computeExtremeVertex(Vector3 rayDir) const;
};
#endif
