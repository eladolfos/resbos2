#ifndef HISTOGRAM_HH
#define HISTOGRAM_HH

#ifdef HAVE_YODA
#include "YODA/Histo1D.h"
#endif

#ifdef HAVE_ROOT
#include "TH1.h"
#endif

#include <string>
#include <vector>

class Histogram {
    public:
        Histogram() = default;
        Histogram(const size_t&, const double& lower, const double& upper, const std::string&, const std::string& path="");
        Histogram(const std::vector<double>&, const std::string&, const std::string& path="");
        virtual ~Histogram() {}

        virtual void Fill(const double& x, const double& wgt=1.0);
        virtual void Scale(const double&);
        virtual void Normalize(const double& norm=1.0);
        virtual double Integral() const;
        virtual double Integral(const size_t&, const size_t&) const;
        virtual void Save() const;
        virtual void Save(const std::string&) const;

    private:
        std::string name, path; 
        std::vector<double> binedges;
        std::vector<double> binvals;
        int FindBin(const double&) const;
};

#ifdef HAVE_YODA
class YODAHistogram : public Histogram {
    public:
        YODAHistogram(const size_t&, const double& lower, const double& upper, const std::string&, const std::string& path="");
        YODAHistogram(const std::vector<double>&, const std::string&, const std::string& path="");
        static YODAHistogram* create(const size_t& nbins, const double& lower, const double& upper, const std::string& name, const std::string& path="") {
            return new YODAHistogram(nbins,lower,upper,name,path);
        }
        static YODAHistogram* create(const std::vector<double>& binedges, const std::string& name, const std::string& path="") {
            return new YODAHistogram(binedges,name,path);
        }
        void Fill(const double& x, const double& wgt=1.0);
        void Scale(const double&);
        void Normalize(const double& norm=1.0);
        double Integral() const;
        double Integral(const size_t&, const size_t&) const;
        void Save() const;
        void Save(const std::string&) const;
    private:
        std::string name, path; 
        YODA::Histo1D histogram;
};
#endif

#ifdef HAVE_ROOT
class ROOTHistogram : public Histogram {
    public:
        ROOTHistogram(const size_t&, const double& lower, const double& upper, const std::string&, const std::string& path="");
        ROOTHistogram(const std::vector<double>&, const std::string&, const std::string& path="");
        static ROOTHistogram* create(const size_t& nbins, const double& lower, const double& upper, const std::string& name, const std::string& path="") {
            return new ROOTHistogram(nbins,lower,upper,name,path);
        }
        static ROOTHistogram* create(const std::vector<double>& binedges, const std::string& name, const std::string& path="") {
            return new ROOTHistogram(binedges,name,path);
        }
        void Fill(const double& x, const double& wgt=1.0);
        void Scale(const double&);
        void Normalize(const double& norm=1.0);
        double Integral() const;
        double Integral(const size_t&, const size_t&) const;
        void Save() const;
        void Save(const std::string&) const;
    private:
        std::string name, path; 
        TH1D* histogram;
};
#endif

#endif
