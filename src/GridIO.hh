#ifndef GRIDIO_HH
#define GRIDIO_HH

#include <map>

#include "Enums.hh"

namespace Utility {
    class Grid3D;
    class Grid2D;
}

typedef std::map<int,Utility::Grid3D*> Grid3D;
typedef std::map<int,Utility::Grid2D*> Grid2D;
namespace IO {
    class Settings;
    class GridIO {
        public:
            GridIO(const Settings&);
            bool FindGrid3D(GridType);
            Grid3D LoadGrid3D() const;
            void SaveGrid3D(Grid3D) const;
            bool FindGrid2D(Conv);
            Grid2D LoadGrid2D() const;
            void SaveGrid2D(Grid2D) const;
        private:
            std::string processName, pdfName, beam;
            int iSet;
            double ecm;
            double C1,C2,C3;
            double muR, muF;
            std::string fname3D,fname2D;
    };
}

#endif
