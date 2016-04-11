#include "grid.hh"

Grid::Grid(std::ifstream &file, std::string type, int minIn, int maxIn, int stepIn) {
	min = 0;
	max = maxIn-minIn;
	step = stepIn;
	std::vector<double> data;	
	std::string value;
	while(std::getline(file,value)) {
		data.push_back(atof(value.c_str()));
	}

	name = type;
	if(max > (int)data.size()) {
		std::cout << " Adjusting " << type << " grid from size: " << max << " to " << data.size() << std::endl;
		max = data.size();
	}
	for(int i = minIn; i <= maxIn; i+=stepIn){
		points.push_back(data[i-1]);
		std::cout << data[i-1] << std::endl;
	}
	length = points.size();
}
