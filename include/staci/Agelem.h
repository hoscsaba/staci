#ifndef AGELEM_H
#define AGELEM_H
#include <iostream>
#include <string_view>
#include <vector>
using namespace std;

class ParameterSensitivity
{
public:
    virtual ~ParameterSensitivity() = default;
    virtual double Get_dfdmu(const string &property) = 0;
};

class FrictionModelConfigurable
{
public:
    virtual ~FrictionModelConfigurable() = default;
    virtual void Set_friction_model(const string &friction_model) = 0;
};

class DistributedResults
{
public:
    virtual ~DistributedResults() = default;
    virtual void build_res() = 0;
    virtual const vector<double> &Get_res(const string &which) = 0;
};

class Agelem
{
protected:
    /// Tomegaram, [kg/s]
    double mp;
    /// Suruseg, [kg/m3]
    double ro;
    /// Referencia keresztmetszet, [m2], a sebesseg kiszamitasahoz hasznaljuk
    double Aref;
    /// Pi
    const double pi = 3.1416;
    /// g
    const double g = 9.81;
    /// Az agelem neve
    string nev;
    /// Az elejen es vegen levo csompont indexe
    int cspe_index, cspv_index;
    /// Az elejen es vegen levo csompont neve
    string cspe_nev, cspv_nev;
    int csp_db;
    /// Folyadekterfogat
    double FolyTerf;
    /// Nyomaseses
    double head_loss;
    /// Standard error message
    void error(const string &function_name, const string &message);
    string out_file;
    int debug_level;
    /// vizkor az elejen
    double tt_start;
    /// vizkor a vegen
    double tt_end;
    /// custom data
    double user1, user2;
    bool enabled;
    bool closed_link_regularization = false;


public:
    void logfile_write(const string &msg, int msg_debug_level);
    /// Konstruktor
    Agelem(const string &nev, double Aref, double mp, double ro);
    /// Konstruktor with travel time
    Agelem(const string &nev, double Aref, double mp, double ro, double tt);
    /// Destruktor
    virtual ~Agelem() = default;

    /// Csomopont beallitasa
    void add_csp(int cspe_index, int cspv_index);
    /// Az agegyenlet erteke, nullara rendezve, v.o.m.-ben
    virtual double f(const vector<double> &state) = 0;
    /// Jacobi: df/dhe, df/dhv, df/dmp, konstans tag
    virtual vector<double> df(const vector<double> &state) = 0;
    /// Inicializacio, mode=0 -> automatikus, mode=1 -> value beirasa
    virtual void Ini(int mode, double value) = 0;
    /// Get double property, Cso es Csatorna akarja elulirja
    virtual double Get_dprop(const string &property) = 0;
    /// Informacio
    virtual string Info();
    /// Get double property, Cso es Csatorna akarja felulirja
    double Get_Aref()
    {
        return Aref;
    }
    /// Set a supported numeric property.
    virtual void Set_dprop(const string &property, double value) = 0;

    /// Tomegaram visszaadasa
    double Get_mp()
    {
        return mp;
    }
    /// Tomegaram beallitasa
    void Set_mp(double x)
    {
        mp = x;
        //cout<<endl<<"mp set to "<<mp<<endl;
    }
    /// Terfogataram visszaadasa
    double Get_Q()
    {
        return mp / ro;
    }
    /// Sebesseg visszaadasa
    double virtual Get_v()
    {
        /*cout << "\n" << nev << "\t mp=" << mp << "\t ro=" << ro << "\t Aref=" << Aref << "\t v="
             << (mp / ro / Aref);*/
        return mp / ro / Aref;
    }
    /// Nev visszaadasa
    const string &Get_nev() const
    {
        return nev;
    }
    /// cspe_nev visszaadasa
    const string &Get_Cspe_Nev() const
    {
        return cspe_nev;
    }
    /// cspv_nev visszaadasa
    const string &Get_Cspv_Nev() const
    {
        return cspv_nev;
    }
    /// cspe_index visszaadasa
    int Get_Cspe_Index()
    {
        return cspe_index;
    }
    /// cspv_nev visszaadasa
    int Get_Cspv_Index()
    {
        return cspv_index;
    }
    /// csp darabszam visszaadasa
    int Get_Csp_db()
    {
        return csp_db;
    }
    /// vizkor a cso elejen
    double Get_tt_start()
    {
        return tt_start;
    }
    /// vizkor a cso vegen
    double Get_tt_end()
    {
        return tt_end;
    }
    /// vizkor a cso elejen - beallitas
    void Set_tt_start(double tmp)
    {
        tt_start = tmp;
    }
    /// vizkor a cso vegen - beallitas
    void Set_tt_end(double tmp)
    {
        tt_end = tmp;
    }
    virtual double Get_FolyTerf()
    {
        return FolyTerf;
    }
    /// Returns the runtime type identifier used throughout STACI.
    virtual string_view GetType() const noexcept = 0;
    void Set_enabled(bool value) { enabled = value; }
    virtual bool Is_enabled() const { return enabled; }
    void SetClosedLinkRegularization(bool value) { closed_link_regularization = value; }
    bool HasClosedLinkRegularization() const { return closed_link_regularization; }
    // EPANET CBIG=1e8 ft/(ft^3/s), converted to m/(kg/s).
    double ClosedLinkResistance() const { return 1.e8 * 0.3048 / (0.028316846592 * ro); }
    double ClosedLinkResidual(const vector<double> &x) const {
        return x[1] + x[3] - x[0] - x[2] + ClosedLinkResistance() * mp;
    }
    vector<double> ClosedLinkDerivative() const { return {-1.0, 1.0, ClosedLinkResistance(), 0.0}; }

    /// Matlab-szeru linearis interpolacio
    vector<double> interp(const vector<double> &x, const vector<double> &y,
                          const vector<double> &xg);
    /// Atlag szamitasa
    double mean(const vector<double> &x);
    /// Vizminoseghez numerikus halo
    void set_up_grid(double a_konc, const vector<double> &a_vel, double a_cL);
    /// Vizminoseghez numerikus halo kiirasa
    string show_grid(double ido);
    /// Vizminoseghez koncentracio- es sebessegeloszlas
    vector<double> konc, vel;
    /// Atlagos koncentracio
    double konc_atlag;
    /// Vizminoseg szamitashoz belso ido nyilvantartasa
    double ido;
    /// Hossz, Csatorna es Cso eseten maga a hossz, az osszes tobbi elemnel 1[m]
    double cL;
    /// Az agelem vegigjarasahoz szukseges ido es idolepes
    double cT, cdt;
    /// Hozz�f�r�s nyom�ses�shez
    double Get_head_loss()
    {
        return head_loss;
    }
    /// Nyom�ses�s �r�sa
    void Set_head_loss(double a_head_loss)
    {
        head_loss = a_head_loss;
    }
    double Get_ro()
    {
        return ro;
    }
    void Set_cdt(double a_cdt)
    {
        cdt = a_cdt;
    }
    void SetLogFile();

    void Set_Aref(double a_Aref)
    {
        Aref = a_Aref;
        // cout << endl << "Agelem " << nev << ": referencia keresztmetszet beallitasa: " << a_Aref << "-> Aref=" << Aref << endl;
        // cin.get();
    }
    bool force_more_iter;
    bool update_diameter;
    /// Setter for user1
    void Set_user1(double val) {
        user1 = val;
    }
    /// Getter for user2
    void Set_user2(double val) {
        user2 = val;
    }
    /// Setter for user1
    double Get_user1() {
        return user1;
    }
    /// Setter for user2
    double Get_user2() {
        return user2;
    }
};
#endif
