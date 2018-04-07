#ifndef HISTOGRAM_HH
#define HISTOGRAM_HH

#ifdef YODA
#include "YODA/Histo1D.h"
#endif

#ifdef ROOT
#include "TH1.h"
#endif

#include <string>
#include <vector>

class Histogram {
    public:
        Histogram(const size_t&, const double& lower, const double& upper, const std::string&, const std::string& path="");
        Histogram(const std::vector<double>&, const std::string&, const std::string& path="");
        virtual void Fill(const double& x, const double& wgt=1.0) = 0;
        virtual void Scale(const double&) = 0;
        virtual void Normalize(const double& norm=1.0) = 0;
        virtual double Integral() const = 0;
        virtual double Integral(const size_t&, const size_t&) const = 0;
        virtual void Save() const;
    private:
        std::string name, path; 
};

#ifdef YODA
class YODAHistogram : public Histogram {
    public:
        YODAHistogram(const size_t&, const double& lower, const double& upper, const std::string&, const std::string& path="");
        YODAHistogram(const std::vector<double>&, const std::string&, const std::string& path="");
        void Fill(const double& x, const double& wgt=1.0);
        void Scale(const double&);
        void Normalize(const double& norm=1.0);
        double Integral() const;
        double Integral(const size_t&, const size_t&) const;
        void Save() const;
    private:
        std::string name, path; 
        Histo1D histogram;
};
#endif

#ifdef ROOT
class ROOTHistogram : public Histogram {
    public:
        ROOTHistogram(const size_t&, const double& lower, const double& upper, const std::string&, const std::string& path="");
        ROOTHistogram(const std::vector<double>&, const std::string&, const std::string& path="");
        void Fill(const double& x, const double& wgt=1.0);
        void Scale(const double&);
        void Normalize(const double& norm=1.0);
        double Integral() const;
        double Integral(const size_t&, const size_t&) const;
        void Save() const;
    private:
        std::string name, path; 
        TH1D* histogram;
};
#endif

#endif
