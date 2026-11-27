#include <iostream>
#include <fstream>
#include <cmath>
#include <algorithm>
#include <map>
#include <stdexcept>


#include "graph.h"
#include "functions.h"
#include "common/timing.hpp"




int main(int argc, char* argv[] ){


    
    /*****************Command line parameters loading*****************************/

    if(argc!=3){
        std::cout << "Usage: " << argv[0] << "  < path_to_edges_file> <rows_to_skip>" << std:: endl; 
        return 0;  
    }

    std::string edges_file= argv[1];
    unsigned int rows_to_skip=std::stoi(argv[2]); 



    /**************************SpGraphbulding and fundamental properties ********************************/


    common::StopWatch mywatch; //measures time


    std::ofstream fileout; 
    std::map<unsigned int, unsigned int> size_count; 
    int N_nodes,N_edges; 



    mywatch.start(); 

    SpGraph G=SpGraph::Build_From_Edges(edges_file,rows_to_skip,true); 
  
    mywatch.stop(); 

    std::cout << "**************************" << "Build time: " << mywatch.elapsed()  << "**************************" << std:: endl; 
    
    mywatch.reset(); 

    
    std::cout << "Graph has " << (N_nodes=G.Get_N_nodes()) << " nodes and " << (N_edges=G.Get_N_edges()) << " edges."; 
    
 
    double density=100.0 * static_cast<double>(N_edges)/ (static_cast<double>(N_nodes) * N_nodes);
    std::cout <<" It is " << std::setprecision(3) << density << "% dense. "; 
    
    
    if(G.Is_Undirected()){
        std:: cout << "Graph is undirected." <<std::endl; 
    }else{
        std:: cout << "Graph is directed." <<std::endl; 
    }

    
    
    /****************************************(Strongly) connected components ********************************************/
    
    
    std::vector <std::vector <uint32_t>> components; 
    int N_components; 
    
    std::string connected= (G.Get_Is_Undirected()) ? "connected" : "strongly connected" ; 

    mywatch.start(); 

  
    if(G.Get_Is_Undirected()){
        N_components=SpGraph::Connected_Components(G,&components); 
    }else{
        N_components=SpGraph::Strongly_Connected_Components(G,&components); 
    }
     
    mywatch.stop(); 

    std::cout << "**************************" << "Connected components time: " << mywatch.elapsed()  << "**************************" << std:: endl; 
    
    mywatch.reset(); 

    // Maps each SCC size to its frequency
    for (auto & component: components){
        size_count[component.size()]++;
    }


    std::cout << "Graph has " << N_components << " " << connected << " components with the following sizes: " << std::endl; 


    //Titles for table columns
    std::vector<std::string> titles(2); 
    
    if(G.Get_Is_Undirected()) titles= {"CC size","# CCs"};
    else titles= {"SCC size","# SCCs"}; 


    std::vector<unsigned int> widths(2); 

    //Computes column widths for table
    widths[0]=std::max(static_cast<int>(titles[0].size()),static_cast<int>(std::ceil(log10(N_nodes)))); 
    widths[1]=std::max(static_cast<int>(titles[1].size()),static_cast<int>(std::ceil(log10(N_components)))); 
  
    
    print_as_table(std::cout,size_count,titles,widths); 


    //orders the components by size (largest at the front)
    std::sort(components.begin(),components.end(),[] (std::vector<uint32_t> a,std::vector<uint32_t> b ) {return a.size() > b.size();}); 

    //Saves largest connected component subgraph 
    SpGraph C=G.SubGraph(components.front()); 
  



   
    if(SpGraph::Is_Connected(C)){std::cout<< "Largest " << connected << " component is indeed "  << connected <<  ". " <<std::endl;}


    std::cout << "Largest " << connected <<  " component has " << C.Get_N_nodes() << " nodes and " << C.Get_N_edges() << " edges."; 
    density=100.0 * static_cast<double>(N_edges)/ (static_cast<double>(N_nodes) * N_nodes);
    std::cout <<" It is " << std::setprecision(3) << density << "% dense. "<<std::endl; 




    /**************************Average lenght of shortest paths *********<***********************/



    mywatch.start(); 

    double average_shortest_paths=SpGraph::Average_Shortest_Path_Lenght(C); 

    mywatch.stop(); 


    std::cout  << "**************************" << "Shortest path time " << mywatch.elapsed()  << "**************************" << std:: endl; 


    std::cout << "Shortest path between nodes is, on average, " << average_shortest_paths << "." <<std::endl; 


    mywatch.reset(); 



    /**************************Clustering coefficient ********************************/




    mywatch.start(); 
   
    double average_clustering,average_degree;



    try{
        if(C.Is_Undirected()){
            average_clustering=G.Undirected_Clustering_Coefficient(&average_degree); 
        }else{
            average_clustering=G.Directed_Clustering_Coefficient(&average_degree); 
        }
    }
    catch (std::bad_alloc & ){
        std::cout<< "My guess is, it's out of memory. Try with a smaller graph next time." <<std::endl; 
    }



    mywatch.stop(); 

    std::cout << "**************************" << "Clustering time: " << mywatch.elapsed()  << "**************************" << std:: endl; 
    
    mywatch.reset(); 

    std::cout << "Average clustering coefficient is " << average_clustering << std::endl; 

    if(C.Is_Undirected()){
       std::cout << "Average node degree is "; 
    }else{
        std::cout << "Average total node degree (in-degree + out-degree) is ";

    }

    std::cout << average_degree  << "." << std::endl; 



   
    return 0; 
}