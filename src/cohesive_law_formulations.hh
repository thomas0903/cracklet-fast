/**
 * @file   cohesive_law_formulations.hh
 * @author Roxane Ferry <roxane.ferry@epfl.ch>
 * @date   Wed Feb 15 10:07:06 2023
 *
 * @brief  Struct describing the formulations of the cohesive laws
 *
 * @section LICENSE
 *
 * cRacklet - A spectral boundary integral method for interface fracture simulation
 * Copyright (©) 2012 - 2013 Fabian Barras
 *               2014 EPFL (Ecole Polytechnique Fédérale de Lausanne)
 *               Laboratory (LSMS - Laboratoire de Simulation en Mécanique des Solides)
 * 
 * cRacklet is the result of a collaboration between the Computational Solid Mechanics 
 * Laboratory (LSMS) of Ecole Polytechnique Fédérale de Lausanne (EPFL), Switzerland 
 * and the Department of Aerospace Engineering of the University of Illinois at 
 * Urbana-Champaign, United States of America.
 * 
 * cRacklet is free software: you can redistribute it and/or modify it under the terms 
 * of the GNU General Public License as published by the Free Software Foundation, 
 * either version 3 of the License, or (at your option) any later version.
 * 
 * cRacklet is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; 
 * without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  
 * See the GNU General Public License for more details.
 * 
 * You should have received a copy of the GNU General Public License along with this program.  
 * If not, see <http://www.gnu.org/licenses/>.
 */
/* -------------------------------------------------------------------------- */
#include "cRacklet_common.hh"
#include <vector>
#include <algorithm>
#include <type_traits>
#include <typeinfo>

/* -------------------------------------------------------------------------- */
/** Per-point fields of a cohesive interface, each an array of n_points values,
    as passed to CohesiveFormulation::updateInterfaceStrength */
struct CohesiveFields {
  UInt n_points;
  const Real * nor_op;
  const Real * shr_op;
  Real * nor_str;
  Real * shr_str;
  UInt * ind_crack;
  const Real * crit_nor_op;
  const Real * crit_shr_op;
  const Real * max_nor_str;
  const Real * max_shr_str;
  const Real * res_nor_str;
  const Real * res_shr_str;
};

/* -------------------------------------------------------------------------- */
struct CohesiveFormulation {
  virtual ~CohesiveFormulation() = default;
  /** Update strength and crack index of every interface point. A point that
      has not opened and is not broken keeps its maximum strength; every other
      point is updated by updateStrengthAndIdCrack. The built-in formulations
      override this method so that the loop over points makes no virtual call
      per point.
      @param fields : the interface fields to read and update
  */
  virtual void updateInterfaceStrength(const CohesiveFields & fields);
  /** Update the state of the interface (normal and shear strength and ind_crack) based on the chosen formulation
      @param &nor_str : (Real) reference to the current normal strength
      @param &shr_str : (Real) reference to the current shear strength
      @param nor_op : (Real) current normal displacement gap
      @param shr_op : (Real) current shear displacement gap
      @param &ind_crack : (UInt) reference to the current crack_id
      @param crit_nor_op : (Real) critical normal opening
      @param crit_shr_op : (Real) critical shear opening
      @param max_nor_str : (Real) max normal strength
      @param max_shr_str : (Real) max shear strength
      @param res_nor_str : (Real) residual normal strength
      @param res_shr_str : (Real) residual shear strength     
  */
  virtual void updateStrengthAndIdCrack(Real &nor_str, Real &shr_str,
				 Real nor_op, Real shr_op,
				 UInt &ind_crack,
				 Real crit_nor_op, Real crit_shr_op,
				 Real max_nor_str, Real max_shr_str,
				 Real res_nor_str, Real res_shr_str) = 0;  
  /** Check if the interface is broken and not in contact. If not in contact, set the strength to its residual value. If in contact the associated ContactLaw has already updated the strength
      @param &nor_str : (Real) reference to the current normal strength
      @param &shr_str : (Real) reference to the current shear strength
      @param &ind_crack : (UInt) reference to the current crack_id
      @param nor_op : (Real) current normal displacement gap
      @param aux : (Real) ratio of the actual displacement gap to the critical opening
      @param crit_aux : (Real) critical value of the ratio (usually 1, but for some formulations is larger and acts as a cut-off) 
      @param res_nor_str : (Real) residual normal strength
      @param res_shr_str : (Real) residual shear strength     
  */
  virtual bool checkIfBroken(Real &nor_str, Real &shr_str, UInt &ind_crack, Real nor_op, Real aux, Real crit_aux, Real res_nor_str, Real res_shr_str){
    
    if ((aux>=crit_aux)||(nor_str==res_nor_str)||(shr_str==res_shr_str)) {
      
      bool in_contact = ((nor_str == res_nor_str)&&(cRacklet::is_negative((nor_op))));
      // The case of contact is handled by the associated ContactLaw
      
      if (!in_contact) { 
        nor_str = res_nor_str;
        shr_str= res_shr_str;
        ind_crack = 2;
      }
      
      return true;
    }
    else
      return false;
  };
};

/* -------------------------------------------------------------------------- */
/** Loop of CohesiveFormulation::updateInterfaceStrength. For a built-in
    formulation (Formulation is its exact type) the per-point method is called
    directly so that it can be inlined. If the object is a subclass that may
    override the per-point method, or Formulation is the abstract base, the
    per-point method is called through virtual dispatch.

    How to read the code below: `formulation.Formulation::update...(...)` names
    the class explicitly, which tells the compiler exactly which function is
    meant, so no virtual lookup happens and the call can be inlined into the
    loop. That is only right when the object really is a `Formulation` and not
    a class derived from it, which the typeid test at the top checks once per
    call. A user formulation derived from a built-in one therefore still gets
    its own per-point method, through the ordinary virtual call.
*/
template <class Formulation>
inline void updateCohesivePoints(Formulation & formulation, const CohesiveFields & f) {

  constexpr bool is_base = std::is_same<Formulation, CohesiveFormulation>::value;
  if (!is_base && typeid(formulation) != typeid(Formulation)) {
    updateCohesivePoints<CohesiveFormulation>(formulation, f);
    return;
  }

  for (UInt i = 0; i < f.n_points; ++i) {

    if ((f.nor_op[i]==0)&&(f.shr_op[i]==0)&&(f.ind_crack[i]!=2)){

      f.nor_str[i] = f.max_nor_str[i];
      f.shr_str[i] = f.max_shr_str[i];
    }

    else {
      Real & nor_str = f.nor_str[i];
      Real & shr_str = f.shr_str[i];
      UInt & ind_crack = f.ind_crack[i];
      if constexpr (is_base)
        formulation.updateStrengthAndIdCrack(nor_str, shr_str, f.nor_op[i], f.shr_op[i],
                                             ind_crack, f.crit_nor_op[i], f.crit_shr_op[i],
                                             f.max_nor_str[i], f.max_shr_str[i],
                                             f.res_nor_str[i], f.res_shr_str[i]);
      else
        formulation.Formulation::updateStrengthAndIdCrack(nor_str, shr_str, f.nor_op[i], f.shr_op[i],
                                                          ind_crack, f.crit_nor_op[i], f.crit_shr_op[i],
                                                          f.max_nor_str[i], f.max_shr_str[i],
                                                          f.res_nor_str[i], f.res_shr_str[i]);
    }
  }
}

/* -------------------------------------------------------------------------- */
inline void CohesiveFormulation::updateInterfaceStrength(const CohesiveFields & fields) {
  updateCohesivePoints(*this, fields);
}

/* -------------------------------------------------------------------------- */

struct RegularCohesiveFormulation : public CohesiveFormulation {
public:
  RegularCohesiveFormulation(){};
  
  void updateStrengthAndIdCrack(Real &nor_str, Real &shr_str,
				Real nor_op, Real shr_op,
				UInt &ind_crack,
				Real crit_nor_op, Real crit_shr_op,
				Real max_nor_str, Real max_shr_str,
				Real res_nor_str, Real res_shr_str) override {
    
    Real aux;
    Real crit_aux = 1.;
    
    aux = sqrt((nor_op/crit_nor_op)*(nor_op/crit_nor_op)+
	       (shr_op/crit_shr_op)*(shr_op/crit_shr_op));
    
    if(!this->checkIfBroken(nor_str,shr_str,ind_crack,nor_op,aux,crit_aux,res_nor_str,res_shr_str)){
      
      nor_str = max_nor_str - (max_nor_str-res_nor_str)*aux;
      shr_str = max_shr_str - (max_shr_str-res_shr_str)*aux;
      ind_crack = 1;
    }
  }

  void updateInterfaceStrength(const CohesiveFields & fields) override {
    updateCohesivePoints(*this, fields);
  }
};

/* -------------------------------------------------------------------------- */
struct RestrengtheningCohesiveFormulation : public CohesiveFormulation {
private:
  Real crit_op_2;
  Real crit_op_3;
  
public:
  RestrengtheningCohesiveFormulation(Real crit_op_2, Real crit_op_3)
    : crit_op_2(crit_op_2), crit_op_3(crit_op_3){};
  
  void updateStrengthAndIdCrack(Real &nor_str, Real &shr_str,
				Real nor_op, Real shr_op,
				UInt &ind_crack,
				Real crit_nor_op, Real crit_shr_op,
				Real max_nor_str, Real max_shr_str,
				Real res_nor_str, Real res_shr_str) override {
    
    Real aux;
    Real aux2;
    Real aux3;
    
    aux = sqrt((nor_op/crit_nor_op)*(nor_op/crit_nor_op)+
	       (shr_op/crit_shr_op)*(shr_op/crit_shr_op));
    aux2 = sqrt((nor_op/crit_op_2)*(nor_op/crit_op_2)+
		(shr_op/crit_op_2)*(shr_op/crit_op_2));
    aux3 = sqrt((nor_op/crit_op_3)*(nor_op/crit_op_3)+
		(shr_op/crit_op_3)*(shr_op/crit_op_3));
    
    if (aux<1) {
      nor_str = max_nor_str - (max_nor_str-res_nor_str)*aux;
      shr_str = max_shr_str - (max_shr_str-res_shr_str)*aux;
      ind_crack = 1;
    }

    else if ((aux2>=1) & (aux3<1)) {
      nor_str = (max_nor_str - res_nor_str)/(crit_op_3 - crit_op_2)*(nor_op-crit_op_2)+res_nor_str;
      shr_str = (max_shr_str - res_shr_str)/(crit_op_3 - crit_op_2)*(shr_op-crit_op_2)+res_shr_str;
      ind_crack = 1;
    }

    else if (aux3>=1) {
      nor_str = max_nor_str;
      shr_str = max_shr_str;
      ind_crack = 2;
    }

    else {
      nor_str = res_nor_str;
      shr_str = res_shr_str;
      ind_crack = 1;
    }
  }

  void updateInterfaceStrength(const CohesiveFields & fields) override {
    updateCohesivePoints(*this, fields);
  }
};    


/* -------------------------------------------------------------------------- */
struct DualCohesiveFormulation : public CohesiveFormulation {
private:
  Real int_nor_op;
  Real int_shr_op;
  Real int_nor_str;
  Real int_shr_str;
  
public:
  DualCohesiveFormulation(Real int_nor_op, Real int_shr_op, Real int_nor_str, Real int_shr_str)
    : int_nor_op(int_nor_op), int_shr_op(int_shr_op), int_nor_str(int_nor_str), int_shr_str(int_shr_str){};
  
  void updateStrengthAndIdCrack(Real &nor_str, Real &shr_str,
				Real nor_op, Real shr_op,
				UInt &ind_crack,
				Real crit_nor_op, Real crit_shr_op,
				Real max_nor_str, Real max_shr_str,
				Real res_nor_str, Real res_shr_str) override {
    
    Real aux;
    Real op;
    Real crit_aux = 1;
    
    aux = sqrt((nor_op/crit_nor_op)*(nor_op/crit_nor_op)+
	       (shr_op/crit_shr_op)*(shr_op/crit_shr_op));
    
    op = sqrt((nor_op*nor_op)+(shr_op*shr_op));
    
    if(!this->checkIfBroken(nor_str,shr_str,ind_crack,nor_op,aux,crit_aux,res_nor_str,res_shr_str)){
      
      if (op/int_shr_op <= 1) {
        nor_str = max_nor_str - (max_nor_str-int_nor_str)/int_nor_op*op;
        shr_str = max_shr_str - (max_shr_str-int_shr_str)/int_shr_op*op;
        ind_crack = 1;
      }
      
      else { //else if (aux < 1) 
        nor_str = (res_nor_str - int_nor_str)*(op-crit_nor_op)/(crit_nor_op-int_nor_op) + res_nor_str;
        shr_str = (res_shr_str - int_shr_str)*(op-crit_shr_op)/(crit_shr_op-int_shr_op) + res_shr_str;
        ind_crack = 1;
      }
    }
  }

  void updateInterfaceStrength(const CohesiveFields & fields) override {
    updateCohesivePoints(*this, fields);
  }
};    
  
/* -------------------------------------------------------------------------- */
struct MultiCohesiveFormulation : public CohesiveFormulation {
private:
  std::vector<Real> op_list;
  std::vector<Real> str_list;
  
public:
  MultiCohesiveFormulation(std::vector<Real> op_list, std::vector<Real> str_list, Real max_shr_str, Real res_shr_str)
    : op_list(op_list), str_list(str_list){
    
    str_list.insert(str_list.begin(), max_shr_str);
    str_list.insert(str_list.end(), res_shr_str);
    op_list.insert(op_list.begin(), 0.0);
    op_list.insert(op_list.end(), 1.0);
    
  };
  
  void updateStrengthAndIdCrack(Real &nor_str, Real &shr_str,
				Real nor_op, Real shr_op,
				UInt &ind_crack,
				Real crit_nor_op, Real crit_shr_op,
				Real max_nor_str, Real max_shr_str,
				Real res_nor_str, Real res_shr_str) override {
    
    Real aux;
    Real crit_aux = 1.;
    Real op;
    
    
    aux = sqrt((nor_op/crit_nor_op)*(nor_op/crit_nor_op)+
	       (shr_op/crit_shr_op)*(shr_op/crit_shr_op));
    
    op = sqrt((nor_op*nor_op)+(shr_op*shr_op));
    
    if(!this->checkIfBroken(nor_str,shr_str,ind_crack,nor_op,aux,crit_aux,res_nor_str,res_shr_str)){
      
      auto it_lower = std::lower_bound(op_list.begin(), op_list.end(), op);
      auto it_upper = std::upper_bound(op_list.begin(), op_list.end(), op);
      
      ind_crack = 1;
      
      if (it_lower == op_list.begin()) {
        // The opening is below the first critical opening: use the peak strength
        nor_str = str_list.front();
        shr_str = str_list.front();
      }
      else if (it_upper == op_list.end()) {
        // The opening is beyond the last critical opening: use the residual strength
        nor_str = str_list.back();
        shr_str = str_list.back();
      }
      else {
        // Interpolate the strength on the segment surrounding the opening
        Real lower_op = *(--it_lower);
        auto idx_lower = std::distance(op_list.begin(), it_lower);
        Real upper_op = *it_upper;
        auto idx_upper = std::distance(op_list.begin(), it_upper);
        
        nor_str = (str_list[idx_lower] - str_list[idx_upper]) / (lower_op - upper_op) * (op - upper_op) + str_list[idx_upper];
        shr_str = (str_list[idx_lower] - str_list[idx_upper]) / (lower_op - upper_op) * (op - upper_op) + str_list[idx_upper];
      }
    }    
  }

  void updateInterfaceStrength(const CohesiveFields & fields) override {
    updateCohesivePoints(*this, fields);
  }
  
};    


/* -------------------------------------------------------------------------- */
struct ExponentialCohesiveFormulation : public CohesiveFormulation {
public:
  ExponentialCohesiveFormulation(){};
  
  void updateStrengthAndIdCrack(Real &nor_str, Real &shr_str,
				Real nor_op, Real shr_op,
				UInt &ind_crack,
				Real crit_nor_op, Real crit_shr_op,
				Real max_nor_str, Real max_shr_str,
				Real res_nor_str, Real res_shr_str) override {
    
    Real aux;
    Real crit_aux = 7.;
    
    aux = sqrt((nor_op/crit_nor_op)*(nor_op/crit_nor_op)+
		(shr_op/crit_shr_op)*(shr_op/crit_shr_op));
    
    if(!this->checkIfBroken(nor_str,shr_str,ind_crack,nor_op,aux,crit_aux,res_nor_str,res_shr_str)){

      ind_crack = 1;
      nor_str = (max_nor_str-res_nor_str)*std::exp(-aux*2)+res_nor_str;
      shr_str = (max_shr_str-res_shr_str)*std::exp(-aux*2)+res_shr_str;
    }
  }  

  void updateInterfaceStrength(const CohesiveFields & fields) override {
    updateCohesivePoints(*this, fields);
  }
};
    
/* -------------------------------------------------------------------------- */
/*
struct CohesiveFormulationCoulomb : public CohesiveFormulation {
  CohesiveFormulationCoulomb(){};
  virtual ~CohesiveFormulationCoulomb(){};
  virtual inline Real getStrength(Real crit_nor_op, Real crit_shr_op, Real nor_op, Real shr_op, Real max_nor_str, 
  Real max_shr_str, Real res_nor_str, Real res_shr_str, Real &nor_str, Real &shr_str){
    Real aux;
    UInt ind_crack;
    Real coeff;
    //Real pressure = CohesiveLawAll::pressure;
    //Real mud = CohesiveLawAll::mud;
    //Real mus = CohesiveLawAll::mus;
    Real pressure;
    Real mud;
    Real mus;
    aux = sqrt((nor_op/crit_nor_op)*(nor_op/crit_nor_op)+
		(shr_op/crit_shr_op)*(shr_op/crit_shr_op));
    
    if (aux>=1) {

      bool in_contact = ((nor_str == res_nor_str)&&(cRacklet::is_negative((nor_op))));
      // the case of contact is handled by the associated ContactLaw
    
      if (!in_contact) { 
        ind_crack = 2;
        coeff = mud;
      }
    }

    else {
      ind_crack = 1;
      coeff = mus - (mus-mud)*aux;
    }

    nor_str = coeff * pressure;
    shr_str = coeff * pressure;

    return ind_crack;
  }
};

*/




    
