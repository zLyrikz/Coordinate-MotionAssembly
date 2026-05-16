//
// Created by ziqwang on 14.01.19.
//

#ifndef TOPOLOCKCREATOR_CONTACTGRAPH_H
#define TOPOLOCKCREATOR_CONTACTGRAPH_H

#include "ContactGraphNode.h"
#include "Mesh/PolyMesh.h"
#include "Modeling/PartGraph.h"
#include "Modeling/ContactModel.h"
#include "Design/DesignParameters.h"
//#include "Utility/TopoObject.h"
#include "Utility/PolyPolyBoolean.h"

#include <string>
#include <map>

#include <iostream>
#include <algorithm>
#include <set>
#include <tbb/tbb.h>
#include <cmath>
#include <vector>

using std::vector;
using std::array;
using pairIJ = std::pair<int, int>;

template<typename Scalar>
class ContactGraph{
public:
    typedef shared_ptr<ContactGraphNode<Scalar>> pContactGraphNode;

    typedef shared_ptr<ContactGraphEdge<Scalar>> pContactGraphEdge;

    typedef weak_ptr<ContactGraphEdge<Scalar>> wpContactGraphEdge;

    typedef weak_ptr<ContactGraphNode<Scalar>> wpContactGraphNode;

    typedef shared_ptr<_Polygon<Scalar>> pPolygon;

    typedef weak_ptr<_Polygon<Scalar>> wpPolygon;

    typedef Matrix<Scalar, 3, 1> Vector3;
    typedef Matrix<Scalar, 2, 1> Vector2;

    typedef shared_ptr<PolyMesh<Scalar>> pPolyMesh;

public:

    // faces of each part
    struct polygonal_face{
        Matrix<Scalar, 3, 1> nrm;// normal
        double D;                // plane equation: nrm*X = D
        int partID;
        int groupID;             // put the face that in the same plane in one group
        wpPolygon polygon;
        double eps;
    };

    // return true iff A<B
    struct plane_contact_compare
    {
    public:
        bool operator()(const polygonal_face &A, const polygonal_face &B) const
        {
            double eps = A.eps / 2;

            if (A.nrm[0] - B.nrm[0] < -eps)
                return true;
            if (A.nrm[0] - B.nrm[0] > eps)
                return false;

            if (A.nrm[1] - B.nrm[1] < -eps)
                return true;
            if (A.nrm[1] - B.nrm[1] > eps)
                return false;

            if (A.nrm[2] - B.nrm[2] < -eps)
                return true;
            if (A.nrm[2] - B.nrm[2] > eps)
                return false;

            if (A.D - B.D < -eps)
                return true;
            if (A.D - B.D > eps)
                return false;

            return false;
        }
    };

public:
    vector<pContactGraphNode> nodes;// each node is a part in the assembly
    vector<pContactGraphEdge> edges;// convex hull of the contact_edges in the same plane
    vector<pContactGraphEdge> contact_edges;// each edge is a contact plane between two parts, two parts can have multiple contact planes, and therefore multiple edges
    vector<std::pair<wpContactGraphNode, wpContactGraphNode>> merged_nodes;

    //automatic generate
    vector<wpContactGraphNode> dynamic_nodes;// include all the nodes not on the boundary (node.isBoundary == false) 

    // abstract contact model

	vector<vector<Eigen::Vector3d>> abstract_contacts_; // for each contact edge, store all the contact normals
private:
    // Class attributes used in constructFromPolyMesh method - Should not be accessed
    vector<pPolyMesh> meshes_input;
    vector<polygonal_face> contact_faces;
    vector<pairIJ> contact_pairs;
    vector<pContactGraphEdge> contact_graphedges;

public:

    explicit ContactGraph();

    ~ContactGraph();

public:
    // each polygonal mesh is a part of the assembly
    // do not find contact among boundary parts
    // static_ID same as the input meshes order
    // dynamic_ID for boundary parts are -1
    bool buildFromMeshes(const vector<pPolyMesh> &meshes,
                         vector<bool> &atBoundary,
                         Scalar eps = 0.002,
                         bool convexhull = true);

    // abstract means no real geometry, only contact planes: n and r
    // here we only have normal n, r is not considered
    // input normal for each contact plane is from smaller part id to larger part id
    bool buildNormalOnlyAbstractGraph(const PartGraph& _part_graph, vector<bool>& _at_boundary, const vector<vector<Vector3>>& _contacts_normals);
    bool buildAbstractGraph(int _num_part, const vector<vector<array<ContactSquare, 2>>>& _contact, vector<bool>& _at_boundary);
    bool buildAbstractGraph(int _num_part, const ContactModel& _contact, vector<bool>& _at_boundary);

public:

    /*************************************************
    *
    *                  Graph Operation
    *
    *************************************************/

    void addNode(pContactGraphNode _node);

    void addContact(pContactGraphNode _nodeA, pContactGraphNode _nodeB, pContactGraphEdge _edge);

    void mergeNode(pContactGraphNode _nodeA, pContactGraphNode _nodeB);

    void finalize();

    void getContactMesh(pPolyMesh &mesh);

private:

    /*************************************************
    *
    *             constructFromPolyMesh methods
    *
    *************************************************/
    
    bool clusterFacesofInputMeshes(Scalar eps);

    void listPotentialContacts(vector<bool> &atBoundary);

    void computeContacts();

    void buildNodes(vector<bool> &atBoundary);

    void buildEdges();

    void computeConvexHullofEdgePolygons();
};

#endif //TOPOLOCKCREATOR_CONTACTGRAPH_H
