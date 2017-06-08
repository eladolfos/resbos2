#ifndef CONVOLUTION_HH
#define CONVOLUTION_HH

class Utility::Grid2D;
class Utility::PDF;

namespace Calc {
  
    // Class to preform the convolutions
    class Convolution {
        public: 
            Convolution(double muF, double muR, int COrder, Scheme scheme) : muF(muF), muR(muR), order(COrder), scheme(scheme) {};
            Utility::Grid2D* GenerateGrid(Utility::PDF *pdf, Utility::Hoppet *hoppet, Conv); 
            void SetMuF(double muF);
            void SetMuR(double muR);
        private:
            double muF, muR;
            int order;
            Scheme scheme;
    }

}

#endif
