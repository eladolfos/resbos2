#ifndef BEAM_HH
#define BEAM_HH

#include <iosfwd>

#include "ResBos/Enums.hh"
#include "ResBos/FourVector.hh"

namespace IO {
    class Settings;
}

namespace ResBos {

class Convolution;

typedef std::map<int,Utility::Grid2D*> ConvGrid;
typedef std::map<ConvValues,double> ConvMap;

class Beam {
    public:
        // Constructors / Destructor
        Beam();
        Beam(int, IO::Settings);
        ~Beam();

        // Get information about the beam
        BeamType GetBeam() const {return beamType;}
        double Energy() const {return energy;}
        inline Utility::PDF* GetPDF() const {return pdf;}
        inline Utility::Hoppet* GetHoppet() const {return hoppet;}
        inline Convolution* GetConvolution() {return convolution;}
        ConvMap CalcMap(int,int,double,double) const;
        double BeamConvolution(int,double,double,Conv) const;

        // Set information about the beam
        void SetBeamEnergy(const double& energy_) {energy = energy_;}
        void SetBeamType(const BeamType& beam_) {beamType = beam_;}
        void SetBeamMomentum(const FourVector& mom) {beamMom = mom;}
        inline void SetPDF(Utility::PDF* pdf_) {pdf = pdf_;}
        inline void SetHoppet(Utility::Hoppet* hoppet_) {hoppet = hoppet_;}
        inline void SetConvolution(Convolution *conv) {convolution = conv;}

        // Stream Operators
        friend std::ostream& operator<<(std::ostream&, const Beam&);

    private:
        // Functions
        double BeamPDF(int,double,double) const;
        double BeamHoppet(int,double,double,int,int j=0,int k=0) const;

        // Variables
        double energy;
        BeamType beamType;
        Utility::PDF *pdf;
        Utility::Hoppet *hoppet;
        Convolution *convolution;
        FourVector beamMom;
};

}

#endif
