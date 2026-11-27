#ifndef _functions
#define _functions

#include <fstream>
#include <iomanip>



/**
    * @brief Reads a file line by line.
    * @param filename File to read.
    * @param process_line Lambda function detailing what to do with each read line. 
    * @param rows_to_skip Number of rows to skip.
    */
void read_file(const std::string& filename, auto process_line, unsigned int rows_to_skip=0) {
    
    
    std::ifstream filein(filename);
    std::string line; 

    if (!filein.is_open()) throw std::runtime_error("File "+filename + " not found.");

    //Skips the rows 
    for(unsigned int i=0; i<rows_to_skip;i++){
        std::getline(filein,line); 
    }
   
    while(getline(filein,line)){
        process_line(line); 
    }

    filein.close();

    return;
}




template <typename map_t> std::ostream & 
    print_as_table(std::ostream & os,const map_t map, std::vector<std::string> titles, std::vector<unsigned int>  widths){


    if(titles.size()!=2 or widths.size()!=2 ){
        throw std::runtime_error("Titles and widths must have size 2."); 
    }
    os << std::setfill('-') << std::setw(widths[0]+widths[1] +3) << "" << std::setfill(' ') << std::endl;

    os << std::left  << std::setw(widths[0]) << titles[0] << " | " 
          << std::right << std::setw(widths[1]) << titles[1] << std::endl;

    os << std::setfill('-') << std::setw(widths[0]+widths[1]+3) << "" << std::setfill(' ') << std::endl;

    for (const auto& [key, value] : map) {
        os << std::left  << std::setw(widths[0]) << key
                << " | " 
                << std::right << std::setw(widths[1]) << value << std::endl;
    }

    os << std::setfill('-') << std::setw(widths[0]+widths[1]+3) << "" << std::setfill(' ') << std::endl;



    return os; 
} 


#endif