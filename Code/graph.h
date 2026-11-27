#ifndef SpGraph_h
#define SpGraph_h


#include <string>
#include <cstdint>

#include <vector>
#include <unordered_map>
#include <limits>
#include <optional>

#include <fstream>

#include <armadillo> 

constexpr double INF=std::numeric_limits<double>::infinity(); 



/**
 * @brief The  `SpGraph` class provides methods for storage and analysis of small-to-medium sparse networks graphs. 
 */

class SpGraph
{
protected:

    std::vector<std::vector<uint32_t>> _Ad_list; /** Stores adjacency list of the graph */
    size_t _N_nodes; ///<Number of nodes in the graph.
    size_t _N_edges; ///<Number of edges in the graph. (For an undirected graph, this is two times the edges)
   
    bool _is_undirected; ///< True if graph is undirected
    bool _is_connected; ///< True if directed graph is connected (undirected) or strongly connected (directed)

    std::optional<arma::sp_mat> _A; ///< If needed, stores graph's adjacency matrix in sparse format.

    std::optional<std::vector<std::string>> _id_to_name; ///< If asked,stores vector of node names indexed by id. 



    /**  Algorithm helpers **/



    /**
     * @brief Implements Breadth First Search algorithm.
     * @param G The graph to analyze.
     * @param source ID of the node to use as source for the search. 
     * @param is_visited vector (indexed by node ID) tracks visited nodes
     * @param d vector (indexed by node ID) contains nodes' distance from source
     * @param parents  vector (indexed by node ID) contains nodes' tree parent ID 
     * @return Average lenght of BFS determined shortest paths.
     */
    static double Breadth_First_Search(SpGraph &G, uint32_t source, std::vector<bool>  & is_visited,
        std::vector<double>  & d,std::vector<uint32_t>  & parents); 


    /**
     * @brief Recursive implementation of Depth First Search. Needed by Connected_Components() and Strongly_Connected_Components().
     * @param G SpGraph to analyze.
     * @param source  ID of the node to use as source for the search.
     * @param is_visited vector (indexed by node ID) tracks visited nodes.
     * @param post_visit_order saves visited nodes, in post-visit order
     * @see Connected_Components(),Strongly_Connected_Components()
     */
    static void Depth_First_Search(SpGraph & G, uint32_t source,
        std::vector<bool>  & is_visited, std::vector<uint32_t> & post_visit_order); 


    
    /**
     * @brief Recursive implementation of Depth First Search on the reverse of given graph. Needed by Strongly_Connected_Components()
     * @param G SpGraph. It will analyze its reverse.
     * @param source  ID of the node to use as source for the search.
     * @param is_visited vector (indexed by node ID) tracks visited nodes.
     * @param post_visit_order saves visited nodes, in post-visit order
     * @see Strongly_Connected_Components()
     */
    static void Reverse_Depth_First_Search(SpGraph & G, uint32_t source, 
        std::vector<bool>  & is_visited,  std::vector<u_int32_t> & post_visit_order); 

     /**
     * @brief Recursive implementation of Depth First Search. 
     * @details Implements DFS algorithm starting from source node. If graph is not connected, 
     * @param G SpGraph to analyze
     * @param
     * @param source  ID of the node to use as source for the search.
     * @see Connected_Components
     */
    static void Iterative_Depth_First_Search(SpGraph & G, uint32_t source, 
            std::vector<bool>  & is_visited, std::vector<uint32_t> & post_visit_order); 



public:

    // ==========================================
    /**  @name Constructors and generators **/
    // ==========================================
    
    ///@{

    SpGraph(){_N_nodes=0;_N_edges=0;_is_connected=false; _is_undirected=false;} 
    
    
    /**
     * @brief Constructs a graph object given its list of edges.
     * @param  adjacency_list_file A file containing the graph's edges. Each edge must occupy a line. Edge endpoints must be comma-separated. 
     * Additional information is allowed, provided its comma-separated from the edge. 
     * @param rows_to_skip Number of initial rows to skip. 
     * @param keep_names If true, stores a map matching node id to names. @ref `_name_to_id`
     * @param error_stream Stream for warning outputs. Defaults to std::cerr
     * @return The generated graph.
     */
    static SpGraph Build_From_Edges(std::string edges_file, unsigned int rows_to_skip=0,bool keep_names=true, std::ostream & error_stream=std::cerr); 



    /**
     * @brief Constructs a subgraph given a set of nodes.
     * @details 
     * _is_undirected and _is_connected attributes are inherited from the parent graph, unless otherwise specified.
     * @param S The subgraph nodes' IDs.  
     * @param is_undirected Set to true only if absolutely sure subgraph is undirected (while your graph may not be).
     * @param is_connected Set to true only if absolutely sure subgraph is connected (while your graph may not be).
     * @return The generated subgraph.
     * @warning Subgraph will not be initialized with an adjacency matrix. S will be sorted. 
     */
    SpGraph SubGraph(std::vector<uint32_t> & S,bool is_undirected=false,bool is_connected=false) const; 

    ///@}

    // ==========================================
    /** @name Print **/
    // ==========================================

    ///@{
    
    /**
     * @brief Overloads the stream insertion operator to print the graph's adjacency list. 
     * @return Reference to the output stream (`os`).
     */
    friend std::ostream& operator<<(std::ostream& os, const SpGraph & G); 
    
      
    /**
     * @brief Print the graph's adjacency list using, if existing, stored node names
     * @return Reference to the output stream (`os`).
     */

    std::ostream& Print_w_Names(std::ostream& os); 

        
    /**
     * @brief Print the graph's edges list.
     * @param use_names If true, and node names have been stored, it prints node names instead of ids 
     * @return Reference to the output stream (`os`).
     */

    std::ostream& Print_Edges(std::ostream& os,bool use_names=false); 





    ///@}


    // ==========================================
    /** @name Properties and data member access **/
    // ==========================================

    ///@{

    size_t Get_N_nodes()const{return _N_nodes;}; /** Returns number of graph's nodes. */
    size_t Get_N_edges()const{return _N_edges;}; /** Returns number of graph's edges. */

    /**
     * @brief Returns the names of the nodes, if saved.
     * @throws std::bad_optional_access if names are not saved. 
    */
    const std::vector<std::string> & Get_Names() const {return _id_to_name.value();} ; 


    /**
     * @brief If the graph's adjacency matrix does not exists, builds it. 
     * @return A reference to the graph's adjacency matrix
    */
    const arma::sp_mat & Get_Adjacency_Matrix(); 
    

    /**
     * @brief Erases adjacency matrix and frees up the memory. 
    */
    void Erase_Adjacency_Matrix(){_A.reset();} 
    

    /**
     * @brief Checks if the graph is undirected. 
     * @param G The graph to analyze.
     * @retval true if graph is undirected. @ref _is_undirected attribute will be set to true.
     * @retval false if graph is directed
     * @warning Adjacency matrix is saved as a data member. Release memory with Erase_Adjacency_Matrix() if no longer needed. 
    */
    bool Is_Undirected(); 

    bool Get_Is_Undirected(){return _is_undirected; }




    /**
     * @brief Checks graph's connectivity. For directed graphs, it checks strong connectivity. 
     * @param G The graph to analyze.
     * @retval true if graph is connected. @ref _is_connected attribute will be set to true.
     * @retval false if graph is not connected.
     */

    static bool Is_Connected(SpGraph & G); 


    bool Get_Is_Connected(){return _is_connected; }


    ///@}


    /** @name Depth First Search and (strongly) connected components  **/



    ///@{


    
    /**
     * @brief Finds the connected components (CCs) of an undirected graph. 
     * @details Connected components of an undirected graph can be found via a simple Depth First Exploration. 
     * Each resulting depth first tree is indeed a connected component. 
     * @param G The graph to analyze.
     * @param connected_components If it points to a vector, vector will be populated with each component set of nodes
     * @return The number of connected components found.
     * @throw std::runtime_error if called on a directed graph. Use Strongly_Connected_Components() instead.
     * @see Depth_First_Search()
     */

    static unsigned int Connected_Components(SpGraph & G,std::vector<std::vector<uint32_t>> * connected_components=nullptr); 



    
    /**
     * @brief Finds the strongly connected components (SCCs) of an directed graph.
     * @details Connected components of an undirected graph can be found via a double Depth First Exploration, 
     * as detailed in https://doi.org/10.1016/j.ejc.2023.10381 (algorithm B).
     * The first exploration (forward search) builds a list of nodes in post-visit order. 
     * The second (backwards search), performs a Depth First Exploration on the reverse graph, 
     * starting from nodes in the reverse of forward search post-visit order. 
     * Each backwards search visits a strongly connected component. 
     * The reverse of a given graph is obtained by swapping all edges (for an undirected graph, it concides with the graph). 
     * @param G The graph to analyze.
     * @param connected_components If it points to a vector, vector will be populated with each component set of nodes. 
     * @return The number of strongly connected components found.
     * @warning For undirected graphs using Connected_Components() should be faster.
     * @see Depth_First_Search()
     * @see Reverse_Depth_First_Search()
     
     */

    static unsigned int Strongly_Connected_Components(SpGraph & G,std::vector<std::vector<uint32_t>> * connected_components=nullptr); 


    ///@}



    /** @name Breadth First Search and shortest path lenght  **/


    ///@{


    
    /**
     * @brief Explores the graph with Breadth First Search. 
     * @details Breadth First Search algorithm started at source identifies the minimal spanning tree with 
     * source as root. Minimal means paths connecting each node to root are the shortest possible.
     * Iterating over all nodes and using yet unvisited nodes as sources for BFSs, one can build 
     * a spanning forest of minimal trees. 
     * @param G The graph to analyze.
     * @param tree_parents If it points to a vector, vector (indexed by node ID) will be populated with nodes' tree parent ID.
     * Tree roots (sources) have themselves as parent.   
     * @param distances If it points to a vector, vector (indexed by node ID) will be populated with nodes' distances from their respective source. 
     */
    static void Breadth_First_Exploration(SpGraph &G,std::vector<double>  * distances=nullptr,std::vector<uint32_t>  * tree_parents=nullptr); 


    
    /**
     * @brief Uses BFS to calculate shortest path lenght between each pair of nodes. It is not yet implemented for non (strongly) connected graphs.
     * @param G The graph to analyze.
     * @return The average lenght of all shortest paths.
     * @throws std::runtime_error if graph is non (strongly) connected 
     * @see Breadth_First_Search
     */
    static double Average_Shortest_Path_Lenght(SpGraph &G); 


    ///@}




    /** @name Clustering and node degrees  **/


    ///@{

    /**
     * @brief Computes average clustering coefficient for a directed graph.
     * @details It computes average clustering coefficient as defined in for directed graphs in https://arxiv.org/abs/physics/0612169 (equation 8). 
     * It needs the graph's adjacency matrix, if it does not exist already, it creates it and saves it as data member. 
     * @param average_tot_degree: if it points to a double value, it will use it to store average of total degrees
     * @param total_degrees: if it points to a vector, it will use it to store total degree for each node.
     * @param clustering_coefficients: if it points to a vector, it will use it to store clustering coefficient for each node.
     * @return The average clustering coefficient of the graph 
     * @warning Adjacency matrix is saved as a data member. Release memory with Erase_Adjacency_Matrix() if no longer needed. 
     * @warning For undirected graphs using Undirected_Clustering_Coefficient() should be faster.
     */
    double Directed_Clustering_Coefficient(double * average_tot_degree=nullptr,std::vector<double> * total_degrees=nullptr,
                                                                        std::vector<double> * clustering_coefficients=nullptr); 



     /**
     * @brief Computes average clustering coefficient for an undirected graph.
     * @details It computes average clustering coefficient as defined by Watts-Strogaz in https://doi.org/10.1038/30918. 
     * Specifically, it uses an equivalent formula reported in (https://arxiv.org/abs/physics/0612169,equation 1).
     * It needs the graph's adjacency matrix, if it does not exist already, it creates it and saves it as data member. 
     * @param average_degree: if it points to a double value, it will use it to store average of degrees
     * @param degrees: if it points to a vector, it will use it to store total degree for each node.
     * @param clustering_coefficients: if it points to a vector, it will use it to store clustering coefficient for each node.
     * @return The average clustering coefficient of the graph. 
     * @throw std::runtime_error if called on a directed graph. Use Directed_Clustering_Coefficient()
     * @warning Adjacency matrix is saved as a data member. Release memory with Erase_Adjacency_Matrix() if no longer needed. 
     */
    double Undirected_Clustering_Coefficient(double * average_degree=nullptr,std::vector<double> * degrees=nullptr,
                                                        std::vector<double> * clustering_coefficients=nullptr); 

    
    
    ///@}


};












#endif