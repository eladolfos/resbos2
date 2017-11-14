#include "GridIO.hh"
#include "Settings.hh"
#include "Grid3D.hh"
#include "Grid2D.hh"

#include <sys/types.h>
#include <sys/stat.h>
#include <unistd.h>
#include <fstream>
#include <deque>
#include <set>

template<typename Out>
void split(const std::string &s, char delim, Out result) {
    std::stringstream ss(s);
    std::string item;
    while(std::getline(ss, item, delim)) {
        if(!item.empty()) *(result++) = item;
    }
}

namespace IO {
    GridIO::GridIO(const Settings &s) {
        processName = s.GetSetting<std::string>("Process");
        pdfName = s.GetSetting<std::string>("PDF");
        iSet = s.GetSetting<int>("iSet");
        ecm = s.GetSetting<double>("ECM");
        beam = s.GetSetting<std::string>("Beam");
        C1 = s.GetSetting<double>("C1");
        C2 = s.GetSetting<double>("C2");
        C3 = s.GetSetting<double>("C3");
        muF = s.GetSetting<double>("muF");
        muR = s.GetSetting<double>("muR");
    }

    bool GridIO::FindGrid3D(GridType mode) {
        // Create filename, and store for later
        fname3D = "Grids/"+processName+beam+std::to_string(ecm)+pdfName+std::to_string(iSet);
        if(mode == GridType::Tot) {
            fname3D += std::to_string(C1)+std::to_string(C2)+std::to_string(C3)+std::to_string(muR)+std::to_string(muF)+".grid";
        } else if(mode == GridType::Resum) {
            fname3D += std::to_string(C1)+std::to_string(C2)+std::to_string(C3)+".grid";
        } else if(mode == GridType::Asym) {
            fname3D += std::to_string(muR)+std::to_string(muF)+"A.grid";
        } else if(mode == GridType::DelSig) {
            fname3D += std::to_string(muR)+std::to_string(muF)+"D.grid";
        }

        struct stat buffer;
        return stat(fname3D.c_str(),&buffer) == 0;
    }

    void GridIO::SaveGrid3D(Grid3D grid) const {
        // Check if the grids directory exists, if it doesn't create it
        struct stat st = {0};
        if(stat("Grids",&st) == -1) {
            mkdir("Grids",0700);
        }

        // Open file name based off the checked for grid
        std::ofstream output(fname3D.c_str());

        for(unsigned int iX = 0; iX < grid.at(0)->GetXDim(); iX++) {
            double x = grid.at(0)->GetX(iX);
            for(unsigned int iY = 0; iY < grid.at(0)->GetYDim(); iY++) {
                double y = grid.at(0)->GetY(iY);
                for(unsigned int iZ = 0; iZ < grid.at(0)->GetZDim(); iZ++) {
                    double z = grid.at(0)->GetZ(iZ);
                    output << x << "  " << y << "  " << z << "  ";
                    for(auto g : grid) {
                        output << g.second->FindPoint(iX,iY,iZ) << "  ";
                    }
                    output << std::endl;
                }
            }
        }


        //char *errMsg = 0;
        //int rc = sqlite3_open(filename.c_str(),&db);
        //if(rc) {
        //    sqlite3_close(db);
        //    throw std::runtime_error("Convolution: Unable to obtain database to store grid");
        //}
        ////Create CXF SQL table
        //std::string sql = "CREATE TABLE CXF(ID INT PRIMARY KEY NOT NULL, PID INT NOT NULL, X REAL NOT NULL, Q REAL NOT NULL, CXF REAL NOT NULL)";
        //rc = sqlite3_exec(db,sql.c_str(),callback,0,&errMsg);
        //if(rc != SQLITE_OK) {
        //    sqlite3_free(errMsg);
        //    throw std::runtime_error("Convolution: Error in SQL execution");
        //}
    }

    Grid3D GridIO::LoadGrid3D() const {
        //Initialize the Grid3D objects
        Grid3D grid;

        std::ifstream input(fname3D.c_str());

        std::vector<double> x, y, z;
        std::set<double> xSet, ySet, zSet;
        std::vector<std::vector<double>> vals;
        std::string dummy;

        while(std::getline(input,dummy)) {
            std::deque<std::string> tokens;
            split(dummy, ' ', std::back_inserter(tokens));
            xSet.insert(std::stod(tokens.front()));
            tokens.pop_front();
            ySet.insert(std::stod(tokens.front()));
            tokens.pop_front();
            zSet.insert(std::stod(tokens.front()));
            tokens.pop_front();
            std::vector<double> val;
            while(tokens.size()!=0) {
                val.push_back(std::stod(tokens.front())); 
                tokens.pop_front();
            }
            vals.push_back(val);
        }

        std::copy(xSet.begin(),xSet.end(),std::back_inserter(x));
        std::copy(ySet.begin(),ySet.end(),std::back_inserter(y));
        std::copy(zSet.begin(),zSet.end(),std::back_inserter(z));

        std::vector<std::vector<double>> valsTranspose(vals[0].size(),std::vector<double>(vals.size()));
        for(int i = 0; i < vals.size(); i++) {
            for(int j = 0; j < vals[0].size(); j++) {
                valsTranspose[j][i] = vals[i][j];
            }
        }

        for(int iGrid = 0; iGrid < vals[0].size(); iGrid++) {
            Utility::Grid3D *g = new Utility::Grid3D(x,y,z,vals[iGrid]);
            grid[iGrid] = g;
        }

        return grid;
    }

    bool GridIO::FindGrid2D(Conv conv) {
        // Make the filename consistent with the load and save functions
        fname2D; 
        switch(conv) {
            case Conv::C1:
                fname2D = "ConvGrids/C1_"+pdfName+"_"+std::to_string(iSet)+".txt";
                break;
            case Conv::C1P1:
                fname2D = "ConvGrids/C1P1_"+pdfName+"_"+std::to_string(iSet)+".txt";
                break;
            case Conv::C1P1P1:
                fname2D = "ConvGrids/C1P1P1_"+pdfName+"_"+std::to_string(iSet)+".txt";
                break;
            case Conv::C1P2:
                fname2D = "ConvGrids/C1P2_"+pdfName+"_"+std::to_string(iSet)+".txt";
                break;
            case Conv::C2:
                fname2D = "ConvGrids/C2_"+pdfName+"_"+std::to_string(iSet)+".txt";
                break;
            case Conv::C2P1:
                fname2D = "ConvGrids/C2P1_"+pdfName+"_"+std::to_string(iSet)+".txt";
                break;
        }

        struct stat buffer;
        return stat(fname2D.c_str(),&buffer) == 0;

    }

    void GridIO::SaveGrid2D(Grid2D grid) const {
        // Check if the grids directory exists, if it doesn't create it
        struct stat st = {0};
        if(stat("ConvGrids",&st) == -1) {
            mkdir("ConvGrids",0700);
        }

        std::ofstream output(fname2D.c_str());

        for(unsigned int iX = 0; iX < grid.at(1) -> GetXDim(); iX++) {
            double x = grid.at(1) -> GetX(iX);
            for(unsigned int iY = 0; iY < grid.at(1) -> GetYDim(); iY++) {
                double y = grid.at(1) -> GetY(iY);
                output << x << "  " << y << "  ";
                for(auto g : grid) {
                    output << g.second->FindPoint(iX,iY) << "  ";
                }
                output << std::endl;
            }
        }


        //char *errMsg = 0;
        //int rc = sqlite3_open(filename.c_str(),&db);
        //if(rc) {
        //    sqlite3_close(db);
        //    throw std::runtime_error("Convolution: Unable to obtain database to store grid");
        //}
        ////Create CXF SQL table
        //std::string sql = "CREATE TABLE CXF(ID INT PRIMARY KEY NOT NULL, PID INT NOT NULL, X REAL NOT NULL, Q REAL NOT NULL, CXF REAL NOT NULL)";
        //rc = sqlite3_exec(db,sql.c_str(),callback,0,&errMsg);
        //if(rc != SQLITE_OK) {
        //    sqlite3_free(errMsg);
        //    throw std::runtime_error("Convolution: Error in SQL execution");
        //}
    }

    Grid2D GridIO::LoadGrid2D() const {
        std::ifstream input(fname2D.c_str());

        std::vector<double> x, y;
        std::set<double> xSet, ySet;
        std::vector<std::vector<double>> vals;
        std::string dummy;

        double xLast = 0, yLast = 0;
        while(std::getline(input,dummy)) {
            std::deque<std::string> tokens;
            split(dummy, ' ', std::back_inserter(tokens));
            xSet.insert(std::stod(tokens.front()));
            tokens.pop_front();
            ySet.insert(std::stod(tokens.front()));
            tokens.pop_front();
            std::vector<double> val;
            while(tokens.size()!=0) {
                val.push_back(std::stod(tokens.front())); 
                tokens.pop_front();
            }
            vals.push_back(val);
        }

        std::copy(xSet.begin(),xSet.end(),std::back_inserter(x));
        std::copy(ySet.begin(),ySet.end(),std::back_inserter(y));

        std::vector<std::vector<double>> valsTranspose(vals[0].size(),std::vector<double>(vals.size()));
        for(int i = 0; i < vals.size(); i++) {
            for(int j = 0; j < vals[0].size(); j++) {
                valsTranspose[j][i] = vals[i][j];
            }
        }

        Grid2D grid;
        for(int iGrid = 0; iGrid < vals[0].size(); iGrid++) {
            Utility::Grid2D *g = new Utility::Grid2D(x,y,valsTranspose[iGrid]);
            grid[iGrid-5] = g;
        }

        return grid;
    }
}
