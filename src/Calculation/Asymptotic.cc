#include "ResBos/ResBos2.hh"
#include "ResBos/Asymptotic.hh"
#include "ResBos/Process.hh"
#include "ResBos/Settings.hh"
#include "ResBos/Convolution.hh"
#include "ResBos/Pdf.hh"
#include "ResBos/HoppetInterface.hh"
#include "ResBos/QCDConst.hh"

namespace ResBos {
    using namespace QCD;
    Registrar Asymptotic::registrar("asym",Asymptotic::Create);

    // Driver function to get Asymptotic piece only at alpha_s^3(A Log + B)
    std::vector<double> Asymptotic::GetAsymptoticAlphas3(double Q, double qt, double y) {
        std::vector<double> asym = {0.0, 0.0};

        // Ensure that the rapidity is in a physically allowed region
        if(fabs(y)>GetYMax(Q,qt)) return asym;

        double x1 = Q/process->ECM()*exp(y); 
        double x2 = Q/process->ECM()*exp(-y); 

        if(x1 > 1 || x2 > 1) {
            return asym;
        }

        asym = CalcTermsAlphas3(x1,x2,Q,qt);
        for(int i = 0; i < asym.size(); i++) 
            asym[i] *= process->Alpi(GetMuR()*Q);
        return asym;
    }

    std::vector<Conv> Asymptotic::GetNeededConvs() const{
        std::vector<Conv> neededGrids;
        if(GetAsymOrder()>1) {
            neededGrids.push_back(Conv::C1);
            neededGrids.push_back(Conv::C1P1);
            if(GetAsymOrder()>2) {
                neededGrids.push_back(Conv::C2);
                neededGrids.push_back(Conv::C1P1P1);
                neededGrids.push_back(Conv::C1P2);
                neededGrids.push_back(Conv::C2P1);
            }
        }
        return neededGrids;
    }

    // Code to obtain alpha_s^3 (A Log + B) piece needed for testing
    std::vector<double> Asymptotic::CalcTermsAlphas3(double x1, double x2, double Q, double qt) const {
        double q_qb=0, qb_q=0;
        double dlnQ = 2*log(Q/qt);
        int nf = process -> NF(GetMuR()*Q); 
        double lnMuR, lnMuF;
        double alpi = process -> Alpi(GetMuR()*Q);
        std::pair<Beam,Beam> beams = process -> GetBeams();
        for(auto parton : process->GetPartons()) {
            ConvMap cMap11 = beams.first.BeamMap(GetAsymOrder(),parton.first, x1,GetMuF()*Q),
                    cMap12 = beams.first.BeamMap(GetAsymOrder(),parton.second,x1,GetMuF()*Q),
                    cMap21 = beams.second.BeamMap(GetAsymOrder(),parton.first, x2,GetMuF()*Q),
                    cMap22 = beams.second.BeamMap(GetAsymOrder(),parton.second,x2,GetMuF()*Q);

            q_qb += (C31(nf,cMap11,cMap22)*dlnQ
                    +C30(nf,Q,cMap11,cMap22))*pow(alpi,2);
            qb_q += (C31(nf,cMap21,cMap12)*dlnQ
                    +C30(nf,Q,cMap21,cMap12))*pow(alpi,2);
            if(parton.first == parton.second) {
                q_qb /= 2.0;
                qb_q /= 2.0;
            }

        }

        // Calculate the symmetric and antisymmetric pieces of the asymptotic piece
        double Asym_1 = q_qb+qb_q;
        double Asym_2 = q_qb-qb_q;

        std::vector<double> Asym = {Asym_1,Asym_2};
        return Asym;
    }

    // Initialize the asymptotic class;
    Asymptotic::Asymptotic(const IO::Settings &s, Process *p) : ResBos(s,p) {
        gType = GridType::Asym;
        SetAsymOrder(s.GetSetting<int>("AsymOrder"));
        SetMuF(s.GetSetting<double>("muF"));
        SetMuR(s.GetSetting<double>("muR"));
    }

    // Driver function to get Asymptotic piece
    std::vector<double> Asymptotic::GetCalc(double Q, double qt, double y) {
        std::vector<double> asym(process->GetChannels()*2,0);

        // Ensure that the rapidity is in a physically allowed region
        if(fabs(y)>GetYMax(Q,qt)) return asym;

        double x1 = Q/process->ECM()*exp(y); 
        double x2 = Q/process->ECM()*exp(-y); 

        if(x1 > 1 || x2 > 1) {
            return asym;
        }

        double coupl = process -> GetCoupling(Q);
        double alpi = process -> Alpi(GetMuR()*Q);

        asym = CalcTerms(x1,x2,Q,qt);
        for(int i = 0; i < asym.size(); i++) 
            asym[i] *= hbarc2*alpi/qt/pow(process->ECM(),2)*coupl;
        return asym;
    }

    std::vector<double> Asymptotic::CalcTerms(double x1, double x2, double Q, double qt) const {
        double dlnQ = 2*log(Q/qt);
        int nf = process -> NF(GetMuR()*Q); 
        double lnMuR, lnMuF;
        std::vector<double> Asym;
        double alpi = process -> Alpi(GetMuR()*Q);
        std::pair<Beam,Beam> beams = process -> GetBeams();
        for(int i = 0; i < process -> GetChannels(); i++) {
            double q_qb=0, qb_q=0;
            for(auto parton : process -> GetPartons(i)) {
                ConvMap cMap11=beams.first.BeamMap(GetAsymOrder(),parton.first, x1,GetMuF()*Q),
                        cMap12=beams.first.BeamMap(GetAsymOrder(),parton.second,x1,GetMuF()*Q),
                        cMap21=beams.second.BeamMap(GetAsymOrder(),parton.first, x2,GetMuF()*Q),
                        cMap22=beams.second.BeamMap(GetAsymOrder(),parton.second,x2,GetMuF()*Q);

                // Alpha_s contribution to asymptotic piece
                q_qb += (C11(nf,cMap11,cMap22)*dlnQ+C10(nf,cMap11,cMap22));
                qb_q += (C11(nf,cMap12,cMap21)*dlnQ+C10(nf,cMap12,cMap21));

                // Alpha_s^2 contribution to asymptotic piece
                if(GetAsymOrder() > 1) {
                    q_qb += (C23(nf,cMap11,cMap22)*pow(dlnQ,3)
                            +C22(nf,cMap11,cMap22)*pow(dlnQ,2)
                            +C21(nf,cMap11,cMap22)*dlnQ
                            +C20(nf,cMap11,cMap22))*alpi;
                    qb_q += (C23(nf,cMap12,cMap21)*pow(dlnQ,3)
                            +C22(nf,cMap12,cMap21)*pow(dlnQ,2)
                            +C21(nf,cMap12,cMap21)*dlnQ
                            +C20(nf,cMap12,cMap21))*alpi;

                    if(GetMuF() != 1 || GetMuR() != 1) {
                        lnMuR = -2*log(GetMuR());
                        lnMuF = -2*log(GetMuF());
                        q_qb += (C21log(nf,cMap11,cMap22,lnMuR,lnMuF)*dlnQ
                                +C20log(nf,cMap11,cMap22,lnMuR,lnMuF))*alpi;
                        qb_q += (C21log(nf,cMap21,cMap12,lnMuR,lnMuF)*dlnQ
                                +C20log(nf,cMap21,cMap12,lnMuR,lnMuF))*alpi;
                    }

                    // Alpha_s^3 contribution to asymptotic piece
                    if(GetAsymOrder() > 2) {
                        q_qb += (C35(nf,cMap11,cMap22)*pow(dlnQ,5)
                                +C34(nf,cMap11,cMap22)*pow(dlnQ,4)
                                +C33(nf,cMap11,cMap22)*pow(dlnQ,3)
                                +C32(nf,cMap11,cMap22)*pow(dlnQ,2)
                                +C31(nf,cMap11,cMap22)*dlnQ
                                +C30(nf,Q,cMap11,cMap22))*pow(alpi,2);
                        qb_q += (C35(nf,cMap21,cMap12)*pow(dlnQ,5)
                                +C34(nf,cMap21,cMap12)*pow(dlnQ,4)
                                +C33(nf,cMap21,cMap12)*pow(dlnQ,3)
                                +C32(nf,cMap21,cMap12)*pow(dlnQ,2)
                                +C31(nf,cMap21,cMap12)*dlnQ
                                +C30(nf,Q,cMap21,cMap12))*pow(alpi,2);
                        if(GetMuF() != 1 || GetMuR() != 1) {
                            q_qb += (C33log(nf,cMap11,cMap22,lnMuR,lnMuF)*pow(dlnQ,3) 
                                    +C32log(nf,cMap11,cMap22,lnMuR,lnMuF)*pow(dlnQ,2)
                                    +C31log(nf,cMap11,cMap22,lnMuR,lnMuF)*dlnQ
                                    +C30log(nf,cMap11,cMap22,lnMuR,lnMuF))*pow(alpi,2);
                            qb_q += (C33log(nf,cMap21,cMap12,lnMuR,lnMuF)*pow(dlnQ,3)
                                    +C32log(nf,cMap21,cMap12,lnMuR,lnMuF)*pow(dlnQ,2)
                                    +C31log(nf,cMap21,cMap12,lnMuR,lnMuF)*dlnQ
                                    +C30log(nf,cMap21,cMap12,lnMuR,lnMuF))*pow(alpi,2);
                        }
                    }
                }
                if(parton.first == parton.second) {
                    q_qb /= 2.0;
                    qb_q /= 2.0;
                }

            }

            // Calculate the symmetric and antisymmetric pieces of the asymptotic piece
            Asym.push_back(q_qb+qb_q);
            Asym.push_back(q_qb-qb_q);
        }

        return Asym;
    }
            
    typedef BDF cv;
    // alpha_s Log Asymptotic function
    double Asymptotic::C11(int nf, ConvMap cmap1, ConvMap cmap2) const {
        return 2*GetA1()*cmap1[cv::PDF]*cmap2[cv::PDF];
    }

    // alpha_s Log^0 Asymptotic function
    double Asymptotic::C10(int nf, ConvMap cmap1, ConvMap cmap2) const {
        return 2*GetB1(nf)*cmap1[cv::PDF]*cmap2[cv::PDF]
             + cmap1[cv::P1]*cmap2[cv::PDF]+cmap2[cv::P1]*cmap1[cv::PDF];
    }

    // alpha_s^2 Log^3 Asymptotic function
    double Asymptotic::C23(int nf, ConvMap cmap1, ConvMap cmap2) const {
        return -pow(GetA1(),2)*cmap1[cv::PDF]*cmap2[cv::PDF];
    }

    // alpha_s^2 Log^2 Asymptotic function
    double Asymptotic::C22(int nf, ConvMap cmap1, ConvMap cmap2) const {
        double A1 = GetA1();

        return A1*(-3*GetB1(nf)+2*beta0(nf))*cmap1[cv::PDF]*cmap2[cv::PDF]
             - 1.5*A1*(cmap1[cv::P1]*cmap2[cv::PDF]+cmap2[cv::P1]*cmap1[cv::PDF]);
    }

    // alpha_s^2 Log Asymptotic function
    double Asymptotic::C21(int nf, ConvMap cmap1, ConvMap cmap2) const {
        double A1 = GetA1();
        double B1 = GetB1(nf);
        double A2 = GetA2(nf);

        return 2*A1*(cmap1[cv::PDF]*cmap2[cv::C1]+cmap2[cv::PDF]*cmap1[cv::C1])
             + 2*(-pow(B1,2)+beta0(nf)*B1+A2)*cmap1[cv::PDF]*cmap2[cv::PDF]
             + (beta0(nf)-2*B1)*(cmap1[cv::PDF]*cmap2[cv::P1]+cmap2[cv::PDF]*cmap1[cv::P1])
             - cmap1[cv::P1]*cmap2[cv::P1]
             -0.5*(cmap1[cv::P1P1]*cmap2[cv::PDF]+cmap2[cv::P1P1]*cmap1[cv::PDF]);
    }

    // alpha_s^2 Log^0 Asymptotic function
    double Asymptotic::C20(int nf, ConvMap cmap1, ConvMap cmap2) const {
        double A1 = GetA1();
        double B1 = GetB1(nf);
        double A2 = GetA2(nf);
        double B2 = GetB2(nf);

        if(GetScheme() == Scheme::CFG) {
            B2 = B2+beta0(nf)*process->H1();
        }

        return (4*ZETA3*pow(A1,2)+2*B2)*cmap1[cv::PDF]*cmap2[cv::PDF]
             + 2*(B1-beta0(nf))*(cmap1[cv::C1]*cmap2[cv::PDF]+cmap2[cv::C1]*cmap1[cv::PDF])
             + cmap1[cv::C1]*cmap2[cv::P1]+cmap2[cv::C1]*cmap1[cv::P1]
             + cmap1[cv::C1P1]*cmap2[cv::PDF]+cmap2[cv::C1P1]*cmap1[cv::PDF]
             + 0.5*(cmap1[cv::P2]*cmap2[cv::PDF]+cmap2[cv::P2]*cmap1[cv::PDF]);
    }

    // alpha_s^3 Log^5 Asymptotic function
    double Asymptotic::C35(int nf, ConvMap cmap1, ConvMap cmap2) const {
        return 0.25*pow(GetA1(),3)*cmap1[cv::PDF]*cmap2[cv::PDF];
    }

    // alpha_s^3 Log^4 Asymptotic function
    double Asymptotic::C34(int nf, ConvMap cmap1, ConvMap cmap2) const {
        double A1 = GetA1();
        double B1 = GetB1(nf);

        return (5.0/4.0*B1-5.0/3.0*beta0(nf))*pow(A1,2)*cmap1[cv::PDF]*cmap2[cv::PDF]
             + 5.0/8.0*pow(A1,2)*(cmap1[cv::P1]*cmap2[cv::PDF]+cmap2[cv::P1]*cmap1[cv::PDF]);
    }


    // alpha_s^3 Log^3 Asymptotic function
    double Asymptotic::C33(int nf, ConvMap cmap1, ConvMap cmap2) const {
        double A1 = GetA1();
        double A2 = GetA2(nf);
        double B1 = GetB1(nf);

        return A1*((-2*A2+2*pow(B1,2)-14.0/3.0*beta0(nf)*B1
                    +2*pow(beta0(nf),2))*cmap1[cv::PDF]*cmap2[cv::PDF]
             + (2*B1-7.0*beta0(nf)/3.0)*(cmap1[cv::P1]*cmap2[cv::PDF]
                                        +cmap2[cv::P1]*cmap1[cv::PDF])
             + (cmap1[cv::P1]*cmap2[cv::P1]
                 +0.5*cmap1[cv::P1P1]*cmap2[cv::PDF]+0.5*cmap2[cv::P1P1]*cmap1[cv::PDF]))
             - pow(A1,2)*(cmap1[cv::C1]*cmap2[cv::PDF]+cmap2[cv::C1]*cmap1[cv::PDF]);
    }

    // alpha_s^3 Log^2 Asymptotic function
    double Asymptotic::C32(int nf, ConvMap cmap1, ConvMap cmap2) const {
        double A1 = GetA1(); 
        double A2 = GetA2(nf); 
        double B1 = GetB1(nf); 
        double B2 = GetB2(nf); 

        if(GetScheme() == Scheme::CFG) {
            B2 = B2+beta0(nf)*process->H1();
        }

        return (-3*B1*A2-3*A1*B2-10*ZETA3*pow(A1,3)+2*beta1(nf)*A1-3*beta0(nf)*pow(B1,2)
                +pow(B1,3)+2*pow(beta0(nf),2)*B1+4*beta0(nf)*A2)*cmap1[cv::PDF]*cmap2[cv::PDF]
             + (3.0/2.0*pow(B1,2)-3*beta0(nf)*B1-3.0/2.0*A2+pow(beta0(nf),2))
                *(cmap1[cv::P1]*cmap2[cv::PDF]+cmap2[cv::P1]*cmap1[cv::PDF])
             - 3.0/4.0*A1*(cmap1[cv::P2]*cmap2[cv::PDF]+cmap2[cv::P2]*cmap1[cv::PDF])
             + (5*beta0(nf)*A1-3*A1*B1)
                *(cmap1[cv::C1]*cmap2[cv::PDF]+cmap2[cv::C1]*cmap1[cv::PDF])
             - 3.0/2.0*A1*(cmap1[cv::C1P1]*cmap2[cv::PDF]+cmap1[cv::C1P1]*cmap2[cv::PDF]
                     +cmap1[cv::C1]*cmap2[cv::P1]+cmap2[cv::C1]*cmap1[cv::P1])
             + 3.0/2.0*(B1-beta0(nf))*(cmap1[cv::P1]*cmap2[cv::P1]
                     +0.5*(cmap1[cv::P1P1]*cmap2[cv::PDF]+cmap2[cv::P1P1]*cmap1[cv::PDF]))
             + 1.0/8.0*(cmap1[cv::P1P1P1]*cmap2[cv::PDF]+cmap2[cv::P1P1P1]*cmap1[cv::PDF]
                     +3*cmap1[cv::P1P1]*cmap2[cv::P1]+3*cmap2[cv::P1P1]*cmap1[cv::P1]);
    }

    // alpha_s^3 Log Asymptotic function
    double Asymptotic::C31(int nf, ConvMap cmap1, ConvMap cmap2) const {
        double A1 = GetA1();
        double A2 = GetA2(nf); 
        double A3 = GetA3(nf); 
        double B1 = GetB1(nf); 
        double B2 = GetB2(nf); 

        if(GetScheme() == Scheme::CFG) {
            B2 = B2+beta0(nf)*process->H1();
        }
       
        double C31Result = (-4*B1*B2-20*ZETA3*pow(A1,2)*B1+80*beta0(nf)/3.0*ZETA3*pow(A1,2)
                +2*beta1(nf)*B1+4*beta0(nf)*B2+2*A3)*cmap1[cv::PDF]*cmap2[cv::PDF]
             - (10*ZETA3*pow(A1,2)+2*B2-beta1(nf))
                *(cmap1[cv::P1]*cmap2[cv::PDF]+cmap2[cv::P1]*cmap1[cv::PDF])
             - 0.25*(cmap1[cv::P2P1]*cmap2[cv::PDF]+cmap2[cv::P2P1]*cmap1[cv::PDF]
                     +cmap1[cv::P1P2]*cmap2[cv::PDF]+cmap2[cv::P1P2]*cmap1[cv::PDF])
             - 0.5*(cmap1[cv::P2]*cmap2[cv::P1]+cmap2[cv::P2]*cmap1[cv::P1])
             + (beta0(nf)-B1)*(cmap1[cv::P2]*cmap2[cv::PDF]+cmap2[cv::P2]*cmap1[cv::PDF])
             + (6*beta0(nf)*B1-2*pow(B1,2)+2*A2-4*pow(beta0(nf),2))
                *(cmap1[cv::C1]*cmap2[cv::PDF]+cmap2[cv::C1]*cmap1[cv::PDF])
             + (3*beta0(nf)-2*B1)*(cmap1[cv::C1P1]*cmap2[cv::PDF]+cmap2[cv::C1P1]*cmap1[cv::PDF]
                     +cmap1[cv::C1]*cmap2[cv::P1]+cmap2[cv::C1]*cmap1[cv::P1])
             + 2*A1*(cmap1[cv::C2]*cmap2[cv::PDF]+cmap2[cv::C2]*cmap1[cv::PDF]
                     +cmap1[cv::C1]*cmap2[cv::C1])
             - (cmap1[cv::C1P1]*cmap2[cv::P1]+cmap2[cv::C1P1]*cmap1[cv::P1])
             - 0.5*(cmap1[cv::C1]*cmap2[cv::P1P1]+cmap2[cv::C1]*cmap1[cv::P1P1]
                     +cmap1[cv::C1P1P1]*cmap2[cv::PDF]+cmap2[cv::C1P1P1]*cmap1[cv::PDF]);
        if(process -> GetInitState() == InitialState::gg) 
            C31Result += 2*A1*cmap1[cv::G1]*cmap2[cv::G1];

        return C31Result;
    }

    // alpha_s^3 Log^0 Asymptotic function
    double Asymptotic::C30(int nf, double Q, ConvMap cmap1, ConvMap cmap2) const {
        double A1 = GetA1();
        double A2 = GetA2(nf); 
        double A3 = GetA3(nf); 
        double B1 = GetB1(nf); 
        double B2 = GetB2(nf); 
        double B3 = GetB3(nf); 

        if(GetScheme() == Scheme::CFG) {
            B2 = B2+beta0(nf)*process->H1();
            B3 = B3+beta1(nf)*process->H1()+2*beta0(nf)*(process->H2(Q)-0.5*pow(process->H1(),2));
        }

        double C30Result =
             (8*ZETA3*A1*A2-12*ZETA5*pow(A1,3)-8*ZETA3*A1*pow(B1,2)+
              56*beta0(nf)/3.0*ZETA3*A1*B1-8*ZETA3*pow(beta0(nf),2)*A1+2*B3)
                *cmap1[cv::PDF]*cmap2[cv::PDF]
             + (28*beta0(nf)/3.0*ZETA3*A1-8*ZETA3*A1*B1)
                *(cmap1[cv::P1]*cmap2[cv::PDF]+cmap2[cv::P1]*cmap1[cv::PDF])
             - 2*ZETA3*A1*(cmap1[cv::P1P1]*cmap2[cv::PDF]+cmap2[cv::P1P1]*cmap1[cv::PDF]
                     +2*cmap1[cv::P1]*cmap2[cv::P1])
             + (4*ZETA3*pow(A1,2)+2*B2-2*beta1(nf))
                *(cmap1[cv::C1]*cmap2[cv::PDF]+cmap2[cv::C1]*cmap1[cv::PDF])
             + 0.5*(cmap1[cv::C1]*cmap2[cv::P2]+cmap2[cv::C1]*cmap1[cv::P2]
                     +cmap1[cv::C1P2]*cmap2[cv::PDF]+cmap2[cv::C1P2]*cmap1[cv::PDF])
             + (2*B1-4*beta0(nf))*(cmap1[cv::C2]*cmap2[cv::PDF]+cmap2[cv::C2]*cmap1[cv::PDF])
             + (cmap1[cv::C2P1]*cmap2[cv::PDF]+cmap2[cv::C2P1]*cmap1[cv::PDF]
                     +cmap1[cv::C2]*cmap2[cv::P1]+cmap2[cv::C2]*cmap1[cv::P1])
             + (2*B1-4*beta0(nf))*(cmap1[cv::C1]*cmap2[cv::C1])
             + (cmap1[cv::C1P1]*cmap2[cv::C1]+cmap2[cv::C1P1]*cmap1[cv::C1])
             + 0.25*(cmap1[cv::P3]*cmap2[cv::PDF]+cmap2[cv::P3]*cmap1[cv::PDF]);
    
        if(process -> GetInitState() == InitialState::gg) 
            C30Result += (2*B1-4*beta0(nf))*cmap1[cv::G1]*cmap2[cv::G1]
                      + (cmap1[cv::G1P1]*cmap2[cv::G1]+cmap2[cv::G1P1]*cmap1[cv::G1]);

        return C30Result;
              
    }

    // alpha_s^2 log Asymptotic muF and muR dependence
    double Asymptotic::C21log(int nf, ConvMap cmap1, ConvMap cmap2, double lnMuR, double lnMuF) const {
        double A1 = GetA1();

        return -2*A1*beta0(nf)*cmap1[cv::PDF]*cmap2[cv::PDF]*lnMuR
            +lnMuF*A1*(cmap1[cv::P1]*cmap2[cv::PDF]+cmap2[cv::P1]*cmap1[cv::PDF]);
    }

    // alpha_s^2 log^0 Asymptotic muF and muR dependence
    double Asymptotic::C20log(int nf, ConvMap cmap1, ConvMap cmap2, double lnMuR, double lnMuF) const {
        double B1 = GetB1(nf);

        return lnMuR*(-2*B1*beta0(nf)*cmap1[cv::PDF]*cmap2[cv::PDF]
                -beta0(nf)*(cmap1[cv::P1]*cmap1[cv::PDF]+cmap2[cv::P1]*cmap1[cv::PDF]))
             + lnMuF*(B1*(cmap1[cv::P1]*cmap2[cv::PDF]+cmap2[cv::P1]*cmap1[cv::PDF])
                     +cmap1[cv::P1]*cmap2[cv::P1]
                     +0.5*(cmap1[cv::P1P1]*cmap2[cv::PDF]+cmap2[cv::P1P1]*cmap1[cv::PDF]));
    }

    // alpha_s^3 log^3 Asymptotic muF and muR dependence
    double Asymptotic::C33log(int nf, ConvMap cmap1, ConvMap cmap2, double lnMuR, double lnMuF) const {
        double A1 = GetA1();

        return pow(A1,2)*(lnMuR*2*beta0(nf)*cmap1[cv::PDF]*cmap2[cv::PDF]
                        - 0.5*lnMuF*(cmap1[cv::P1]*cmap2[cv::PDF]+cmap2[cv::P1]*cmap1[cv::PDF]));
    }

    // alpha_s^3 log^2 Asymptotic muF and muR dependence
    double Asymptotic::C32log(int nf, ConvMap cmap1, ConvMap cmap2, double lnMuR, double lnMuF) const {
        double A1 = GetA1();
        double B1 = GetB1(nf);

        return A1*(lnMuR*((6*B1*beta0(nf)-4*pow(beta0(nf),2))*cmap1[cv::PDF]*cmap2[cv::PDF]
                        +3*beta0(nf)*(cmap1[cv::P1]*cmap2[cv::PDF]+cmap2[cv::P1]*cmap1[cv::PDF]))
                 + lnMuF*((beta0(nf)-3.0/2.0*B1)*(
                        cmap1[cv::P1]*cmap2[cv::PDF]+cmap2[cv::P1]*cmap1[cv::PDF])
                        -3.0/2.0*(cmap1[cv::P1]*cmap2[cv::P1]
                        +0.5*cmap1[cv::P1P1]*cmap2[cv::PDF]+0.5*cmap2[cv::P1P1]*cmap1[cv::PDF])));
    }

    // alpha_s^3 log Asymptotic muF and muR dependence
    double Asymptotic::C31log(int nf, ConvMap cmap1, ConvMap cmap2, double lnMuR, double lnMuF) const {

    }

    // alpha_s^3 log^0 Asymptotic muF and muR dependence
    double Asymptotic::C30log(int nf, ConvMap cmap1, ConvMap cmap2, double lnMuR, double lnMuF) const {

    }

}
