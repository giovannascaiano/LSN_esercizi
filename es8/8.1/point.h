#ifndef point_h
#define point_h

#include <cmath>

class point {

public:
//costruttori e distruttore
    point() {
        m_x = 0;
        m_y = 0;
        m_z = 0;
    }
	point(double x, double y, double z) {
        m_x = x;
        m_y = y;
        m_z = z;
    }	
	~point(){};
	
//metodo per ottenere la distanza del punto da un altro punto
	double distanza (point& p) const {return sqrt(pow(m_x-p.GetX(),2) + pow(m_y-p.GetY(),2) + pow(m_z-p.GetZ(),2));}
//metodo per ottenere il modulo del vettore identificato dal punto 
	double mod () const {return sqrt(m_x*m_x + m_y*m_y + m_z*m_z);}
		
	double GetX() const {return m_x;}
	double GetY() const {return m_y;}
	double GetZ() const {return m_z;}
		
	void SetX(double x) {m_x=x;}
	void SetY(double y) {m_y=y;}
	void SetZ(double z) {m_z=z;}
		
	private:
	
	double m_x, m_y, m_z;

};

#endif // point_h
