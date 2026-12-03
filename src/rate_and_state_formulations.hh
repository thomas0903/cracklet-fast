/**
 * @file   rate_and_state_formulations.hh
 * @author Fabian Barras <fabian.barras@epfl.ch>
 * @author Thibault Roch <thibault.roch@epfl.ch>
 * @date   Fri Feb 24 16:41:05 2017
 *
 * @brief  Struct describing the rate and state law formulations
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
struct StateEvolution {
  StateEvolution(){};
  virtual ~StateEvolution(){};
  virtual inline Real operator()(Real rate, Real state, Real D, Real delta_t){
    return (1-rate*state/D)*delta_t;
  }
  virtual inline Real getSteadyState(Real rate, Real D) {
    return D/rate;
  }
};

/* -------------------------------------------------------------------------- */
struct SlipStateEvolution : public StateEvolution {
  SlipStateEvolution(){};
  virtual ~SlipStateEvolution(){};
  virtual inline Real operator()(Real rate, Real state, Real D, Real delta_t){
    return -rate*state/D*log(rate*state/D)*delta_t;
  }
  virtual inline Real getSteadyState(Real rate, Real D) {
    return D/rate;
  }
};

/* -------------------------------------------------------------------------- */
struct RegularizedStateEvolution : public StateEvolution {
  RegularizedStateEvolution(Real v0){this->v0=v0;};
  virtual ~RegularizedStateEvolution(){};
  inline Real operator()(Real rate, Real state, Real D, Real delta_t){
    return (1-sqrt(rate*rate+v0*v0)*state/D)*delta_t;
  }
  virtual inline Real getSteadyState(Real rate, Real D) {
    return D/sqrt(rate*rate+v0*v0);
  }

private:
  Real v0;
};

/* -------------------------------------------------------------------------- */
struct ExpStateEvolution : public StateEvolution {
  ExpStateEvolution(Real v0) { this->v0 = v0; };
  virtual ~ExpStateEvolution(){};
  virtual inline Real operator()(Real rate, Real state, Real D, Real delta_t) {
    Real custom_state = log(v0 * state / D);
    Real custom_state_evol = v0 / D * exp(-custom_state) - rate / D;
    Real new_custom_state = custom_state + custom_state_evol * delta_t;
    return exp(new_custom_state) * D / v0 - state;
  }
  virtual inline Real getSteadyState(Real rate, Real D) { return D / rate; }

private:
  Real v0;
};

/* -------------------------------------------------------------------------- */
struct HybridStateEvolution : public StateEvolution {
  HybridStateEvolution() {};
  virtual ~HybridStateEvolution(){};
  virtual inline Real operator()(Real rate, Real state, Real D, Real delta_t) {
    long double Pi1 = state / delta_t;
    long double Pi2 = rate * state / D;

    if (Pi2 >= 1) {
      return state * (exp((1 - Pi2) / Pi1) - 1);
    }
    return state * ((1 - Pi2) / Pi1);
  }
  virtual inline Real getSteadyState(Real rate, Real D) { return D / rate; }
};

/* -------------------------------------------------------------------------- */
/* A friction formulation defines, by overriding the virtual methods below:
     stateLog            the term of the friction coefficient that depends on
                         the state alone (a logarithm of the state)
     frictionAtStateLog  the friction coefficient, from the slip rate and
                         stateLog
     tangentAtStateLog   its derivative with respect to the slip rate
     getSteadyTangent    the derivative of the steady-state friction
                         coefficient with respect to the steady slip rate
     getStableState      the state at which the friction balances a traction
   The Newton iterations on the slip rate keep the state fixed, so they
   compute stateLog once per solve and call the two others in every
   iteration. operator() and getTangent, the friction coefficient and its
   derivative from the state itself, are built from these methods and are
   final: a formulation that overrides them, as upstream's formulations did,
   would not be used by the solver, and the final makes that a compile
   error. Callers of operator() and getTangent get the same values as
   before. */
struct RandSFormulation {
  RandSFormulation(){};
  virtual ~RandSFormulation(){};
  virtual inline Real operator()(Real rate, Real state, Real a, Real b, Real D,
				 Real f0, Real rate_st, Real state_st) final {
    return frictionAtStateLog(rate, stateLog(state, state_st), a, b, f0, rate_st);
  }
  virtual inline Real getTangent(Real rate, Real state, Real a, Real b, Real D,
				 Real f0, Real rate_st, Real state_st) final {
    return tangentAtStateLog(rate, stateLog(state, state_st), a, b, f0, rate_st);
  }
  virtual inline Real stateLog(Real state, Real state_st){
    return log(1+state/state_st);
  }
  virtual inline Real frictionAtStateLog(Real rate, Real state_log, Real a, Real b,
					 Real f0, Real rate_st){
    return f0 + a*log(1+rate/rate_st)+b*f0*state_log;
  }
  virtual inline Real tangentAtStateLog(Real rate, Real state_log, Real a, Real b,
					Real f0, Real rate_st){
    return a/(rate_st+rate);
  }
  virtual inline Real getSteadyTangent(Real rate, Real state, Real a, Real b, Real D,
				       Real f0, Real rate_st, Real state_st){
    return a/(rate_st+rate) - b*f0*D/(rate*rate*state_st+rate*D);
  }
  virtual inline Real getStableState(Real interface_traction, Real sigma_0, Real rate,
				     Real a, Real b, Real D, Real f0, Real rate_st, Real state_st) {
    return 0;
  }
};

/* -------------------------------------------------------------------------- */
struct WeakeningRandSFormulation : public RandSFormulation {
  WeakeningRandSFormulation(){};
  virtual ~WeakeningRandSFormulation(){};
  virtual inline Real stateLog(Real state, Real state_st){
    return log(state/state_st);
  }
  virtual inline Real frictionAtStateLog(Real rate, Real state_log, Real a, Real b,
					 Real f0, Real rate_st){
    return f0 + a*log(rate/rate_st)+b*f0*state_log;
  }
  virtual inline Real tangentAtStateLog(Real rate, Real state_log, Real a, Real b,
					Real f0, Real rate_st){
    return a/rate;
  }
  virtual inline Real getSteadyTangent(Real rate, Real state, Real a, Real b, Real D,
				       Real f0, Real rate_st, Real state_st){
    return (a-b*f0)/rate - b*f0/rate;
  }
  virtual inline Real getStableState(Real interface_traction, Real sigma_0, Real rate,
				     Real a, Real b, Real D, Real f0, Real rate_st, Real state_st) {
    Real ln = (interface_traction/sigma_0 - f0 - a*log(rate/rate_st))/(b*f0);
    return state_st*exp(ln);
  }
};

/* -------------------------------------------------------------------------- */
struct RegularizedRandSFormulation : public RandSFormulation {
  /** Constructor. Assign the frictional parameters v0
   */
  RegularizedRandSFormulation(Real v0){
    this->v0=v0;}

  /** Standard destructor
   */
  virtual ~RegularizedRandSFormulation(){};
  /** Compute the friction coefficient, with state_log = log(1+state/state_st)
   */
  virtual inline Real frictionAtStateLog(Real rate, Real state_log, Real a, Real b,
					 Real f0, Real rate_st){
    return (1+b*state_log)*(f0/sqrt(1+v0*v0/(rate*rate))+a*log(1+rate/rate_st));
  }
  /** Compute and return the slope of the friction law
      @param rate - sliding velocity of a point
      @param state_log - log(1+state/state_st), with state the state variable of a point
      @param a - R&S parameter 
      @param b - R&S parameter 
      @param f0 - R&S parameter 
      @param rate_st - R&S parameter 
   */
  virtual inline Real tangentAtStateLog(Real rate, Real state_log, Real a, Real b,
					Real f0, Real rate_st){
    return (1+b*state_log)*(f0*v0*v0/(pow(rate*rate+v0*v0,1.5))+a/(rate+rate_st));
  }
  /** Compute and return the slope of the steady state friction law
   */
  virtual inline Real getSteadyTangent(Real rate, Real state, Real a, Real b, Real D,
				       Real f0, Real rate_st, Real state_st){

    return (1+b*log(1+D/(sqrt(rate*rate+v0*v0)*state_st)))*(f0*v0*v0/(pow((rate*rate+v0*v0),1.5))+a/(rate+rate_st))
      - b*D*rate/(state_st*(pow((rate*rate+v0*v0),1.5))*(1+D/(sqrt(rate*rate+v0*v0)*state_st)))*(f0/(sqrt(1+(v0/rate)*(v0/rate)))+a*log(1+rate/rate_st));
  }
  /** Compute and return the state value satisfying steady state
   */
  virtual inline Real getStableState(Real interface_traction, Real sigma_0, Real rate,
				     Real a, Real b, Real D, Real f0, Real rate_st, Real state_st) {
    Real ln = interface_traction/(b*sigma_0*(f0/sqrt(1+v0*v0/(rate*rate))+a*log(1+rate/rate_st)))-1/b;
    return state_st*(exp(ln)-1);
  }
  
public:
  /** Velocity that regularize the friction value at low velocity.
   */
  Real v0;
};

/* -------------------------------------------------------------------------- */
struct RegularizedWeakeningRandSFormulation : public RandSFormulation {
  /** Constructor. Assign the frictional parameters v0
   */
  RegularizedWeakeningRandSFormulation(Real v0){
    this->v0=v0;}

  /** Standard destructor
   */
  virtual ~RegularizedWeakeningRandSFormulation(){};
  /** The logarithm of the state in the friction coefficient
   */
  virtual inline Real stateLog(Real state, Real state_st){
    return log(state/state_st);
  }
  /** Compute the friction coefficient, with state_log = log(state/state_st)
   */
  virtual inline Real frictionAtStateLog(Real rate, Real state_log, Real a, Real b,
					 Real f0, Real rate_st){
    return (1+b*state_log)*(f0/sqrt(1+v0*v0/(rate*rate))+a*log(1+rate/rate_st));
  }
  /** Compute and return the slope of the friction law
      @param rate - sliding velocity of a point
      @param state_log - log(state/state_st), with state the state variable of a point
      @param a - R&S parameter 
      @param b - R&S parameter 
      @param f0 - R&S parameter 
      @param rate_st - R&S parameter 
   */
  virtual inline Real tangentAtStateLog(Real rate, Real state_log, Real a, Real b,
					Real f0, Real rate_st){
    return (1+b*state_log)*(f0*v0*v0/(pow(rate*rate+v0*v0,1.5))+a/(rate+rate_st));
  }
  /** Compute and return the slope of the steady state friction law
   */
  virtual inline Real getSteadyTangent(Real rate, Real state, Real a, Real b, Real D,
				       Real f0, Real rate_st, Real state_st){

    return (1+b*log(D/(sqrt(rate*rate+v0*v0)*state_st)))*(f0*v0*v0/(pow((rate*rate+v0*v0),1.5))+a/(rate+rate_st))
 - b*D*rate/(state_st*(pow((rate*rate+v0*v0),1.5))*(D/(sqrt(rate*rate+v0*v0)*state_st)))*(f0/(sqrt(1+(v0/rate)*(v0/rate)))+a*log(1+rate/rate_st));
  }
  /** Compute and return the state value satisfying steady state
   */
  virtual inline Real getStableState(Real interface_traction, Real sigma_0, Real rate,
				     Real a, Real b, Real D, Real f0, Real rate_st, Real state_st) {
    Real ln = interface_traction/(b*sigma_0*(f0/sqrt(1+v0*v0/(rate*rate))+a*log(1+rate/rate_st)))-1/b;
    return state_st*exp(ln);
  }
  
public:
  /** Velocity that regularize the friction value at low velocity.
   */
  Real v0;
};
