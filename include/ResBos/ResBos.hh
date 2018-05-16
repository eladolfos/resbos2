#ifndef RESBOS_HH
#define RESBOS_HH

namespace ResBos {

class Beam;
class Calculation;
class Process;
class Settings;

enum class Scheme;

class ResBos {
    public:
        // ResBos constructors and destructors
        ResBos();
        ~ResBos();

        // ResBos driver functions
        std::function<double(double*, double)> GetXSect();
        double XSect(double*, double);

        // Process interface
        void SetProcess(Process* p) {process = p;}
        Process* GetProcess() const {return process;} 
        double H1() const;
        double H2(const int nf = 5, const double q = 0) const;
        double ME(const std::vector<double>, const std::vector<double>) const;
        double GetCoupling(const double) const;
        double GetCxFCxF(const double, const double, const double) const;

        // Setting interface
        void SetSettings(Settings* s) {settings = s;}
        Settings* GetSettings() const {return settings;}
        template<typename T> T GetSetting(std::string) const;
        bool KeyExists(const std::string) const;

        // Beam interface
        void SetBeams(std::pair<Beam,Beam> b) {beams = b;}
        std::pair<Beam, Beam> GetBeams() const {return beams;} 

        // Calculation interface
        void SetCalculation(Calculation* c) {calc = c;}
        Calculation* GetCalculation() const {return calc;} 
        Scheme GetScheme() const;
        std::vector<double> GetCalc(double,double,double);

    private:
        Settings* settings; 
        Process* process;
        std::pair<Beam,Beam> beams;
        Calculation* calc;
};

}

#endif
