/**
 * @file   cohesive_law_viscoelastic.hh
 * @author Thibault Roch <thibault.roch@epfl.ch>
 * @date   Wed Nov 18 18:56:06 2020
 *
 * @brief  Class describing a coupled slip/opening weakening interface with velocity dependance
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
#ifndef __COHESIVE_LAW_VISCOELASTIC__
#define __COHESIVE_LAW_VISCOELASTIC__
/* -------------------------------------------------------------------------- */
#include "cohesive_law.hh"
#include "cohesive_law_viscoelastic_formulations.hh"
/* -------------------------------------------------------------------------- */

class CohesiveLawViscoelastic : public CohesiveLaw {

  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */
public:
  
  CohesiveLawViscoelastic();

  virtual ~CohesiveLawViscoelastic();
  
  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */
public:

  /** formulation with linear strenghtening */
  void initLinearFormulation();
  /** formulation with quadratic strenghtening */
  void initQuadraticFormulation();
  /** formulation with power law strenghtening */
  void initPowerLawFormulation();
  
  /** Initialize interface fields */
  void initInterfaceConditions();
  
protected:
  
  /** update interface strength from cohesive law */
  void updateCohesiveLaw() override;
  /** Compute velocities */
  void computeVelocities() override;
  /** Update the strength of the points [begin, end) */
  void updateStrengthOfPoints(UInt begin, UInt end,
                              const CrackProfile & nor_opening,
                              const CrackProfile & shr_opening) override;
  /** Compute the velocities of the points [begin, end) */
  void computeVelocitiesOfPoints(UInt begin, UInt end) override;
  /** True when the object is exactly a CohesiveLawViscoelastic and its contact
      law, if any, is a built-in one (see CohesiveLaw) */
  bool canUpdatePointsConcurrently() const override;
  /** A point of this law costs about 270 ns (Newton iterations of the
      viscoelastic strength), 25 times a point of CohesiveLaw, so its loops
      pay off on threads from much smaller interfaces. Solve time of the
      viscoelastic_2d benchmark case (512 points, 5000 steps), median of
      three runs on a 16-core AMD EPYC Milan, law serial / on threads, in s:

        threads   default        OMP_WAIT_POLICY=passive
        2         1.81 / 1.73    1.81 / 1.76
        3         1.55 / 1.43    2.26 / 1.57
        4         1.39 / 1.22    2.13 / 1.38
        8         1.16 / 0.88    1.64 / 1.11
        16        1.09 / 0.75    1.52 / 1.32

      Smaller interfaces were not measured and stay serial. */
  cRacklet::ThreadThreshold pointLoopThreshold() const override {
    return viscoelastic_point_threshold;
  }
  static constexpr cRacklet::ThreadThreshold viscoelastic_point_threshold = {512, 512, 0};
  /** Compute normal velocities in case of relative slip */
  inline void computeIndepNormalVelocities(UInt ix, UInt iz);
  /** Compute shear velocities with a given shear strength */
  inline void computeShearVelocities(Real strength, UInt elem);
  /** Compute shear velocities in case of relative slip */
  inline void computeIndepShearVelocities(Real strength, UInt elem);
  /** Compute velocities in the case of contact at crack type */
  inline void computeContactVelocities(UInt ix, UInt iz);

  /* ------------------------------------------------------------------------ */
  /* Accessors                                                                */
  /* ------------------------------------------------------------------------ */
public:

  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */
private:

  /** Parameters */
  Real c_s;
  
  /** Limiting velocity */
  std::vector<Real> lim_velocity;

  /** Previous velocity used in computing the following one! */
  std::vector<Real> prev_nor_vel;
  std::vector<Real> prev_shr_vel;
  
  /** Equivalent opening */
  std::vector<Real> op_eq;
  
  // Abstract object representing the associated viscoelastic formulation
  std::shared_ptr<ViscoelasticFormulation> visco_formulation;
  
};


/* -------------------------------------------------------------------------- */
/* inline functions                                       

                    */
/* -------------------------------------------------------------------------- */

inline CohesiveLawViscoelastic::~CohesiveLawViscoelastic(){
  
}							


#include "cohesive_law_viscoelastic_inline_impl.hh"

#endif /* __COHESIVE_LAW_VISCOELASTIC__ */
