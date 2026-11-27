#include "graph.h"

#include <string>
#include <cstdint>

#include <vector>
#include <unordered_map>
#include <stack>

#include <stdexcept>
#include <optional>

#include <fstream>

#include <armadillo> 



#include "functions.h"


/**  Constructors and generators **/

SpGraph SpGraph::Build_From_Edges(std::string edges_file, unsigned int rows_to_skip, bool keep_names, std::ostream & error_stream){
    

    SpGraph G; 

    std::unordered_map<std::string,uint32_t> name_to_id; 

    std::vector<std::string> names; 
    
    uint32_t next_id=0; 

    unsigned int number_of_duplicate_edges=0;
    unsigned int number_of_invalid_lines=0;

    
    read_file(edges_file,
    [&] (std::string & line) {
       
        //Gets edge's endpoint names, ignoring all additional columns         
        size_t c1 = line.find(',');
        if (c1 == std::string::npos) { number_of_invalid_lines++; return; }
        size_t c2 = line.find(',', c1 + 1);
        
        std::string  node1 = line.substr(0, c1);
        std::string  node2 = line.substr(c1 + 1, c2 - c1 - 1);

        if (node1.empty() || node2.empty()) { number_of_invalid_lines++; return; }

       
        //Maps not previously encountered node name to id and viceversa (for reverse lookup). 
        //Otherwise, looks for nodes id 
       
        auto [it_1, inserted_1] = name_to_id.try_emplace(node1,next_id); 
        if (inserted_1){
            next_id++; 
            names.emplace_back(node1); 
            G._Ad_list.emplace_back(); 
        }
        
       
        auto [it_2, inserted_2] = name_to_id.try_emplace(node2,next_id); 
        if (inserted_2) {
            next_id++; 
            names.emplace_back(node2);
            G._Ad_list.emplace_back(); 
            
        }
    

        //Adds the edge to adjacency list
        G._Ad_list[it_1->second].push_back(it_2->second); 
          
    },
    rows_to_skip
    ); 
  
    G._N_nodes=next_id; 
    G._N_edges=0; 

    //Removes duplicate edges
    for(auto & neighbors : G._Ad_list){
        std::sort(neighbors.begin(),neighbors.end()); 
        auto unique_end=std::unique(neighbors.begin(),neighbors.end()); 
        if(unique_end!= neighbors.end()){
            number_of_duplicate_edges+=std::distance(unique_end,neighbors.end()); 
            neighbors.erase(unique_end,neighbors.end()); 
            neighbors.shrink_to_fit();
        }
        G._N_edges+=neighbors.size(); 
    }
    
    
    if(number_of_invalid_lines>0){
        error_stream << number_of_invalid_lines << " invalid lines were found and have been ignored." << std::endl; 
    }
    if(number_of_duplicate_edges>0){
        error_stream << number_of_duplicate_edges << " duplicate edges were found and have been ignored." << std::endl; 
    }
    

    if(keep_names){
        G._id_to_name.emplace(std::move(names)); 
    }

    return G; 
}


SpGraph SpGraph::SubGraph(std::vector<uint32_t> & S,bool is_undirected,bool is_connected)const{
    

    if(S.empty()){
        throw std::runtime_error("Empty set of nodes."); 
    }

    SpGraph G;
    G._is_connected=_is_connected or is_connected; 
    G._is_undirected=_is_undirected or is_undirected; 
    G._N_nodes = S.size();
    G._Ad_list.reserve(G._N_nodes); 



  //sorts the vector for binary search
    std::sort(S.begin(),S.end()); 


    if(S.back()>=_N_nodes){
        throw std::runtime_error("Invalid set of nodes provided. All nodes in S must belong to the graph."); 
    }




   //Filters edges, retaining only those having both endpoints in the subgraph
    G._N_edges=0;
    for (uint32_t i=0; i<S.size(); i++) {   
        G._Ad_list.emplace_back(); 
        auto & ith_nbrs=_Ad_list[S[i]]; 
        for (auto j : ith_nbrs){
            auto it = std::lower_bound(S.begin(),S.end(),j); 
            if(it!=S.end() and *it==j){
                uint32_t j_id=std::distance(S.begin(),it); //id is position in s
                G._Ad_list[i].push_back(j_id);
                G._N_edges++;

            }
        
        }     
    }



    return G;
}



/**  Print **/


std::ostream& operator<<(std::ostream& os, const SpGraph& G){
    

    for(uint32_t i=0; i < G._N_nodes; i++){
        os << i << "|"; 
        const auto& neighbors = G._Ad_list[i];
        bool is_first=true;
        for(auto & j: neighbors){ 
            if(!is_first){ //Prints comma before every node but the first
                os<< ",";
            }
            os << j;
            is_first=false;
        }

        os << "\n"; 
    }   

    return os;
}


std::ostream& SpGraph::Print_w_Names(std::ostream& os){

    if(!_id_to_name){
        std::cerr << "Warning: no node names found, printing IDs instead." << std::endl;  
        os << this; 
        return os; 
    } 

    auto & name =_id_to_name.value();
    for(uint32_t i=0; i < _N_nodes; i++){
        os << i << "|"; 
        const auto& neighbors = _Ad_list[i];
        bool is_first=true;
        for(auto & j: neighbors){ 
            if(!is_first){ //Prints comma before every node but the first
                os<< ",";
            }
            os << name[j];
            is_first=false;
        }

        os << "\n"; 
    }   

    return os;

}


std::ostream& SpGraph::Print_Edges(std::ostream& os,bool use_names){

    if(use_names and !_id_to_name){
        std::cerr << "Warning: no node names found, printing IDs instead." << std::endl;  
        use_names=false; 
    } 


    auto & name =_id_to_name.value();
    for(uint32_t i=0; i < _N_nodes; i++){
        const auto& neighbors = _Ad_list[i];
        for(auto & j: neighbors){ 
            if(use_names){
                os << name[i] << "," <<  name[j];
            }else{
                os << i << "," <<  j;
            }
            os << "\n"; 

        }
    }   

    return os;

}



/** Properties and data members access **/


const arma::sp_mat & SpGraph::Get_Adjacency_Matrix() {


    //If adjacency matrix already exists, returns it

    if(_A) return _A.value(); 
       

    //Builds transpose of adjacency matrix 

    arma::uvec rowind(_N_edges);
    arma::uvec colptr(_N_nodes+1);
    arma::vec values(_N_edges,arma::fill::ones); 
 

    arma::uword start=0; 
    arma::uword i=0; //Counts nodes

    for(auto & i_nbrs: _Ad_list){
        colptr[i++] = start;
        for (uint32_t j : i_nbrs) rowind[start++] = j;
    }

    colptr[_N_nodes] = start;

    arma::sp_mat A_T(rowind,colptr,values,_N_nodes,_N_nodes,false); 

    //Transposes and stores the matrix
    _A=std::make_optional(A_T.t());

    return _A.value(); 

}




bool  SpGraph::Is_Undirected() {
    const arma::sp_mat& A = Get_Adjacency_Matrix();
    
    if(A.is_symmetric()){
        _is_undirected=true;
    }
    return _is_undirected; 
}



bool SpGraph::Is_Connected(SpGraph& G){
    if(G._is_undirected){
        if(Connected_Components(G)==1) G._is_connected=true; 
    }else{
        if(Strongly_Connected_Components(G)==1) G._is_connected=true;
    }
    return G._is_connected;
}




/** Depth First Search and (strongly) connected components **/





unsigned int SpGraph::Connected_Components(SpGraph& G,std::vector<std::vector<uint32_t>> * connected_components){


    if(!G._is_undirected){
        throw std::runtime_error("Only works for undirected graphs. Please use Strongly_Connected_Components instead."); 
    }

    if(connected_components != nullptr) connected_components->clear();

   
    std::vector<bool> is_visited (G._N_nodes); //Gets initialized to false

    std::vector<uint32_t> appo; //temporary vector

    unsigned int N_components=0; 

    //Performs Depth First Search exploration
    for(uint32_t i=0; i < G._N_nodes; i++){
        if(!is_visited[i]){ 
            appo.clear(); 
            Iterative_Depth_First_Search(G,i,is_visited,appo);
            if(connected_components!=nullptr){
                connected_components->emplace_back(std::move(appo)); 
            }
            N_components++; 
        }
    }

    return N_components; 

}


 /*

unsigned int SpGraph::Strongly_Connected_Components(SpGraph& G,std::vector<std::vector<uint32_t>> * connected_components){


  
    if(G._is_undirected){
        std::cerr << "Warning: graph is undirected. Consider using Connected_Components() instead." << std::endl;
    }


    if(connected_components != nullptr) connected_components->clear();

   
    std::vector<bool> is_visited (G._N_nodes); //Gets initialized to false
    std::vector<bool> is_visited1 (G._N_nodes); //Gets initialized to false

    std::vector<uint32_t> fw_search_post_order; //temporary vector
    std::vector<uint32_t> appo; //temporary vector
    

    unsigned int N_components=0; 

    //Performs two Depth First Search explorations: one on the graph, one on the graph with reversed edges
    for(uint32_t i=0; i < G._N_nodes; i++){
        if(!is_visited[i]){ 
            fw_search_post_order.clear(); 
            Depth_First_Search(G,i,is_visited,fw_search_post_order); 
            //Strongly connected components are subsets of weakly connected components
            for(auto it_j=fw_search_post_order.rbegin(); it_j!=fw_search_post_order.rend(); it_j++){
                appo.clear();
                if(!is_visited1[*it_j]){
                    Reverse_Depth_First_Search(G,*it_j,is_visited1,appo);
                    if(connected_components!=nullptr){
                        connected_components->emplace_back(std::move(appo)); 
                    }
                    N_components++; 
                }
                
            }    
        }
    }

    return N_components; 

}


*/



unsigned int SpGraph::Strongly_Connected_Components(SpGraph& G,std::vector<std::vector<uint32_t>> * connected_components){


  
    if(G._is_undirected){
        std::cerr << "Warning: graph is undirected. Consider using Connected_Components() instead." << std::endl;
    }


    if(connected_components != nullptr) connected_components->clear();

   
    std::vector<bool> fw_search_visited (G._N_nodes); //Gets initialized to false
    std::vector<bool> bw_search_visited (G._N_nodes); //Gets initialized to false

    std::vector<uint32_t> fw_search_post_order; //saves nodes in post-order of foward search
    std::vector<uint32_t> appo; //temporary vector
    

    unsigned int N_components=0; 

    //Performs two Depth First Search explorations: one on the graph, one on the graph with reversed edges
    for(uint32_t i=0; i < G._N_nodes; i++){
        if(!fw_search_visited[i]){ 
            Depth_First_Search(G,i,fw_search_visited,fw_search_post_order); 
        }
    }

    for(auto it_j=fw_search_post_order.rbegin(); it_j!=fw_search_post_order.rend(); it_j++){
                appo.clear();
                if(!bw_search_visited[*it_j]){
                    Reverse_Depth_First_Search(G,*it_j,bw_search_visited,appo);
                    if(connected_components!=nullptr){
                        connected_components->emplace_back(std::move(appo)); 
                    }
                    N_components++; 
                }
                
    }    

    return N_components; 

}
















/** Breadth First Search and shortest paths **/





void SpGraph::Breadth_First_Exploration(SpGraph&G,std::vector<double>  * distances,
    std::vector<uint32_t>  * tree_parents){

    std::vector<bool>   is_visited(G._N_nodes); //Gets initialized to false
    std::vector<double>  d(G._N_nodes,INF); 
    std::vector<uint32_t>   parents(_N_nodes);
    for(uint32_t i=0; i<G._N_nodes; i++){
        if(!is_visited[i]) Breadth_First_Search(G,i,is_visited,d,parents); 
    }

    if(distances!=nullptr){
        *distances = std::move(d); 
    }
    if(tree_parents!=nullptr){
        *tree_parents = std::move(parents); 
    }
}




double SpGraph::Average_Shortest_Path_Lenght(SpGraph&G){

    if(!G._is_connected){
        throw std::invalid_argument("Not yet implemented for non-connected graphs. If the graph is directed, it must be strongly connected.");  
    }



    std::vector<bool>   is_visited(G._N_nodes); //Gets initialized to false
    std::vector<double>  d(G._N_nodes,INF); 
    std::vector<uint32_t>  parents(G._N_nodes); //Discarded 



    double shortest_paths_average=0; 

    for(uint32_t i=0; i< G._N_nodes; i++){
        shortest_paths_average+= Breadth_First_Search(G,i,is_visited,d,parents);

        //Clears vectors for reuse
        std::fill(is_visited.begin(), is_visited.end(), false); 
        std::fill(d.begin(), d.end(), INF); 
    }


    return shortest_paths_average/(G._N_nodes); 


} 





/* Clustering and node degrees */



double SpGraph::Directed_Clustering_Coefficient(double * average_tot_degree,std::vector<double> * total_degrees,std::vector<double> * clustering_coefficients){


    if(_is_undirected){
        std::cerr << "Warning: graph is undirected. Consider using Undirected_Clustering_Coefficient() instead." << std::endl;
    }


    const arma::sp_mat& A = Get_Adjacency_Matrix();


    arma::sp_mat B= A + A.t();  


    arma::vec tot_degree = arma::sum(B,1).as_dense();  //tot_degree=in_degree+out_degree 

    if(average_tot_degree!=nullptr){
        *average_tot_degree=arma::mean(tot_degree); 
    }
    if(total_degrees!=nullptr){
        *total_degrees= arma::conv_to<std::vector<double>>::from(tot_degree);
    }


    arma::vec bilateral_edges=arma::diagvec(A*A).as_dense(); 

    arma::vec formed_triangles=arma::diagvec(B*B*B).as_dense()/2; //For each node computes all triangles of which it is a vertex

    arma::vec possible_triangles= (tot_degree%(tot_degree-1) -2*bilateral_edges); //For each node computes all possible triangles of which it is a vertex


    possible_triangles=1/possible_triangles; 
    possible_triangles.replace(arma::datum::inf,0); //If possible triangles for node are 0, clustering coefficient is defined as 0

 
    arma::vec local_clustering=formed_triangles%possible_triangles; 
    
    if(clustering_coefficients!=nullptr){
        *clustering_coefficients = arma::conv_to<std::vector<double>>::from(local_clustering);
    }


    return arma::mean(local_clustering); 

}


double SpGraph::Undirected_Clustering_Coefficient(double * average_degree,std::vector<double> * degrees,std::vector<double> * clustering_coefficients){


    if(!_is_undirected){
        throw std::runtime_error("Only works for undirected graphs. Please use Directed_Clustering_Coefficient() instead."); 
    }


    const arma::sp_mat& A = Get_Adjacency_Matrix();

    

    arma::vec degree = arma::sum(A,0).as_dense().t();  //tot_degree=in_degree+out_degree 

    if(average_degree!=nullptr){
        *average_degree=arma::mean(degree); 
    }
    if(degrees!=nullptr){
        *degrees= arma::conv_to<std::vector<double>>::from(degree);
    }


    arma::vec formed_triangles=arma::diagvec(A*A*A).as_dense(); //For each node computes all triangles of which it is a vertex

    arma::vec possible_triangles= degree%(degree-1) ; //For each node computes all possible triangles of which it is a vertex


    possible_triangles=1/possible_triangles; 
    possible_triangles.replace(arma::datum::inf,0); //If possible triangles for node are 0, clustering coefficient is defined as 0

 
    arma::vec local_clustering=formed_triangles%possible_triangles; 



    if(clustering_coefficients!=nullptr){
        *clustering_coefficients = arma::conv_to<std::vector<double>>::from(local_clustering);
    }


    return arma::mean(local_clustering); 




}








/** Algorithm helpers **/






double SpGraph::Breadth_First_Search(SpGraph&G, uint32_t source, std::vector<bool>  & is_visited,
        std::vector<double>  & d,std::vector<uint32_t>  & parents){

    
    if(!G._is_connected){
        std::cerr << "Warning. SpGraphis not strongly connected. Algorithm will return a partial tree." << std::endl; 
    }
    double average_path_lenght=0; 

    std::deque<uint32_t> F; 
    uint32_t i;

    d[source]=0; 
    is_visited[source]=true; 
    parents[source]=source;
    F.push_back(source); 

 


    while(!F.empty()){
        i=F.front();
        F.pop_front(); 
        for(auto j : G._Ad_list[i]){
            if(!is_visited[j]){
                is_visited[j]=true; 
                d[j]=d[i]+1; 
                parents[j]=i; 
                F.push_back(j); 
            }
        }
        
        average_path_lenght+=d[i];  
    }


    return average_path_lenght/(G._N_nodes-1); 

}



void SpGraph::Depth_First_Search(SpGraph& G, uint32_t source, std::vector<bool>  & is_visited,  std::vector<u_int32_t> & post_visit_order){

  

    is_visited[source]= true;  


    for(auto j : G._Ad_list[source]){
        if(!is_visited[j]) Depth_First_Search(G,j,is_visited,post_visit_order);
    }

    post_visit_order.push_back(source); 


}


void SpGraph::Reverse_Depth_First_Search(SpGraph& G, uint32_t i, std::vector<bool>  & is_visited,  std::vector<u_int32_t> & post_visit_order){

  
    const arma::sp_mat & A=G.Get_Adjacency_Matrix(); 

    is_visited[i]= true;  


    auto rowind=A.row_indices; 
    auto colptr=A.col_ptrs; 

    size_t i_nbrs_start=colptr[i]; 
    size_t i_nbrs_end=colptr[i+1]; 



    for(size_t j_pos=i_nbrs_start; j_pos < i_nbrs_end; j_pos++ ){
        uint32_t j=rowind[j_pos]; 
        if(!is_visited[j]) Reverse_Depth_First_Search(G,j,is_visited,post_visit_order);
    }

    post_visit_order.push_back(i); 


}








void SpGraph::Iterative_Depth_First_Search(SpGraph& G, uint32_t source, std::vector<bool> & is_visited,  std::vector<uint32_t> & post_visit_order){



    std::vector<uint32_t> P; //stack

    P.push_back(source); 

    while(!P.empty()){

        uint32_t i=P.back();
        P.pop_back(); 

        if(!is_visited[i]){
            is_visited[i]=true; 
            post_visit_order.push_back(i);

            for(auto it_j=G._Ad_list[i].rbegin(); it_j!=G._Ad_list[i].rend(); it_j++){
                P.push_back(*it_j); 
            }
        }

    }


}
