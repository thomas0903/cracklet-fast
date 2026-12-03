Interface Law
=============

cRacklet has several interfacial behavior implemented which are described in this section. These law are listed in :cpp:enum:`FractureLawType <FractureLawType>`.

Mixed-mode cohesive laws
------------------------

This type of cohesive law has its strength decreasing with the opening. The opening considered here is the norm of the opening displacement, thus taking into account both normal and shear componenets. The critical displacement :math:`\delta_c` is the critical displacement required to transition from the peak stress :math:`\tau_c` to the residual value :math:`\tau_r` (By default is 0). 
To create and initialize this type of law, you should do::

   #include "interfacer.hh"
   #include "cohesive_law_all.hh"

   int main(){

   // Model creation...

   Interfacer<_coupled_cohesive> interfacer(*model);
   CohesiveLawAll& cohesive_law = dynamic_cast<CohesiveLawAll&>((model->getInterfaceLaw()));

   }


Linear slip-weakening law
^^^^^^^^^^^^^^^^^^^^^^^^^

.. figure:: figures/linear.svg
   :width: 50%
   :align: center

   Linear slip-weakening law

The shear and normal components can be prescribed independantly. While the norm of the opening :math:`||\delta||` is lower than :math:`\delta_c`, the strength is given by:  

.. math::
   \tau^{str} = \left( \tau_c - \tau_r \right) \left(1- ||\delta||/\delta_c \right)

If :math:`||\delta||` is larger than :math:`\delta_c`, the strength is given by:

.. math::
   \tau^{str} = \tau_r

To initialize the law, you should do::

   cohesive_law.initRegularFormulation();

Examples using C++ or the python interface are given in ``examples/005_friction/mode_III_slip_weakening`` and ``examples/python/004-mode-III-slip-weakening/mode_III_slip_weakening.py``.

Dual slip-weakening law
^^^^^^^^^^^^^^^^^^^^^^^

.. figure:: figures/dual.svg
   :width: 50%
   :align: center

   Dual slip-weakening law.

A dual law with two different weakening rates defines as:

.. math::
   \tau^{str} = \left\{
       \begin{array}{ll}
           \tau_c - \left(\tau_c - \tau_i \right) ||\delta|| / \delta_c^i & \mbox{if } ||\delta|| \leq \delta_c^i, \\
           \tau_i - \left(\tau_i - \tau_r \right) \left(||\delta|| - \delta_c^i\right) / \left(\delta_c - \delta_c^i\right) & \mbox{if } \delta_c^i < ||\delta|| \leq \delta_c, \\
           \tau_r & \mbox{else}.
       \end{array}
   \right.



where :math:`\tau_i` is the intermediate stress, :math:`\delta_c^i` is the intermediate critical displacement. The shear and normal components of the intermediate stress and critical displacement can be prescribed independantly.

To initialize the law, you should do::

   cohesive_law.initDualFormulation(int_n_open, int_s_open, int_n_str, int_s_str);

where ``int_n_open`` and ``int_s_open`` are the intermediate critical displacements in normal and shear directions, and ``int_n_str`` and ``int_s_str`` are the intermediate stresses in normal and shear directions.

Examples using C++ or the python interface are given in ``examples/005_friction/mode_III_dual_slip_weakening`` and ``examples/python/004-mode-III-slip-weakening/mode_III_dual_slip_weakening.py``.

Multilinear slip-weakening law
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. figure:: figures/multi.svg
   :width: 50%
   :align: center

   Multilinear slip-weakening law.

A multilinear slip-weakening law is defined on the same principle as the dual slip-weakening law, but with several intermediate critical displacements and stresses.

To initialize the law, you should do::

   cohesive_law.initMultiFormulation(op_list, str_list);

where ``op_list`` is a vector of critical displacements and ``str_list`` is a vector of stresses. The size of the two vectors should be the same.
``op_list`` should be in ascending order while ``str_list`` should be in descending order. The first element of ``op_list`` is the critical displacement at which the peak stress is reached, and the last element of ``op_list`` is the critical displacement at which the residual stress is reached.

Examples using C++ or the python interface are given in ``examples/005_friction/mode_III_multi_slip_weakening`` and ``examples/python/004-mode-III-slip-weakening/mode_III_multi_slip_weakening.py``.

Restrengthening slip-weakening law
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. figure:: figures/restren.svg
   :width: 50%
   :align: center

   Restrengthening slip-weakening law.

A slip-weakening law with a restrengthening branch is defined as a linear slip-weakening law in which slip decreases linearly from the peak to residual strength over the distance :math:`\delta_c`, remains constant at the residual strength up to :math:`\delta_c^2`, and then increase linearly back to the peak strength between :math:`\delta_c^2` and :math:`\delta_c^3`. 

The strength is given by:

.. math::
   \tau^{str} = \left\{
       \begin{array}{ll}
         \left( \tau_c - \tau_r \right) \left(1- ||\delta||/\delta_c \right) & \mbox{if } ||\delta|| \leq \delta_c, \\
         \tau_r & \mbox{if } \delta_c < ||\delta|| \leq \delta_c^2, \\
         \tau_r + \left(\tau_c - \tau_r \right) (||\delta|| - \delta_c^2)/(\delta_c^3 - \delta_c^2) & \mbox{if } \delta_c^2 < ||\delta|| < \delta_c^3, \\
         \tau_c & \mbox{else}.
       \end{array}
   \right.

To initialize the law, you should do::

   cohesive_law.initRestrengtheningFormulation(crit_op_2, crit_op_3);

where ``crit_op_2`` is :math:`\delta_c^2`, and ``crit_op_3`` is :math:`\delta_c^3`.

Examples using C++ or the python interface are given in ``examples/005_friction/mode_III_restrengthening_slip_weakening`` and ``examples/python/004-mode-III-slip-weakening/mode_III_restrengthening_slip_weakening``.

Exponential slip-weakening law
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. figure:: figures/expo.svg
   :width: 50%
   :align: center

   Exponential slip-weakening law.

The exponential slip-weakening law is defined as:

.. math::

   \tau^{str} = (\tau_c - \tau_r) \cdot \exp(-2 \cdot (||\delta|| / \delta_c)) + \tau_r.

With this definition, a linear and an exponential slip-weakening law with the same parameters have the same fracture energy.

To initialize the law, you should do::
   cohesive_law.initExponentialFormulation();

Examples using C++ or the python interface are given in ``examples/005_friction/mode_III_exponential_slip_weakening`` and ``examples/python/004-mode-III-slip-weakening/mode_III_exponential_slip_weakening.py``.


Friction law for cohesive law
-----------------------------

In addition to the mixed-mode cohesive law, one can defined a friction law to handle cases when the surfaces are in contact with each others. 

Coulomb friction
^^^^^^^^^^^^^^^^

The shear strength is given by the normal stress :math:`\sigma_{yy}` multiplied by a constant friction coefficient :math:`\mu`

.. math::
   \tau^{str} = \sigma_{yy} \mu
   
Regularized Coulomb friction
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The classical formulation of Coulomb friction might result in ill-posedness of the friction problem. A simplified regularization is thus implemented, based on `Prakash (1998) <https://asmedigitalcollection.asme.org/tribology/article/120/1/97/439195/Frictional-Response-of-Sliding-Interfaces>`_ and `Rubin and Ampuero (2007) <https://agupubs.onlinelibrary.wiley.com/doi/abs/10.1029/2006JB004337>`_ . The contact pressure is regularized as:

.. math::
   \frac{\tilde{\sigma}_{yy}}{dt} = -\frac{1}{t^*}\left(\tilde{\sigma}_{yy} - \sigma{yy} \right)

with :math:`t^*` a regularization parameter. The strength is computed as

.. math::
   \tau^{str} = \tilde{\sigma}_{yy} \mu

Rate and state friction
-----------------------

The rate and state framework involve two functionnals: one for the friction coefficient :math:`f(v,\phi)` and one evolution law for the state variable :math:`\dot\phi = g(v,\phi)`. Several variations of the friction law and the evolution law are available in cRacklet. Their exact formulations are summarized here: 

Pure Weakening Formulation
^^^^^^^^^^^^^^^^^^^^^^^^^^

This formulation is based on the one originaly proposed by `Dieterich (1979) <https://doi.org/10.1029/JB084iB05p02161>`_ and `Ruina (1983) <https://doi.org/10.5194/npg-15-1-2008>`_ :

.. math::
   f(v,\phi) = f_0 + a \log \left(v/v_* \right) + b f_0 \log \left(\phi / \phi_* \right)

Standard Formulation
^^^^^^^^^^^^^^^^^^^^

This formulation is a modified version of the original formulation proposed by `Dieterich (1979) <https://doi.org/10.1029/JB084iB05p02161>`_ and `Ruina (1983) <https://doi.org/10.5194/npg-15-1-2008>`_ , with the addition of :math:`+1` in the logarithm.

.. math::
   f(v,\phi) = f_0 + a \log \left(1+v/v_* \right) + b f_0 \log \left(1 + \phi / \phi_* \right)

Regularized Formulation
^^^^^^^^^^^^^^^^^^^^^^^

This formulation is a generic N-shape friction law, as supported by experimental observations `Bar-Sinai & al. (2014) <https://doi.org/10.1002/2013JB010586>`_ . See `Brener & al. (2018) <https://doi.org/10.1103/PhysRevLett.121.234302>`_ for a discussion of the physical sense of each term and the comparison with more conventional rate and state friction law.. The steady-state friction is strenghtening at low and high velocities, and has a velocity-weakening branch at intermediate velocities.

.. math::
   f(v,\phi) = \left( 1 + b \log \left(1+ \frac{\phi}{\phi_*} \right) \right) \left( \frac{f_0}{  \sqrt{\left(  1+v_0^2 / v^2 \right)} } + a \log \left( 1+\frac{v}{v_*} \right) \right)

Regularized Weakening
^^^^^^^^^^^^^^^^^^^^^

This formulation is derived from the N-shape one, with the omission of the :math:`+1` term in the :math:`log` of :math:`\phi` term, resulting in the absence of the velocity-strengthening branch at high velocites.
   
.. math::
   f(v,\phi) = \left( 1 + b \log \left(\frac{\phi}{\phi_*} \right) \right) \left( \frac{f_0}{  \sqrt{\left(  1+v_0^2 / v^2 \right)} } + a \log \left( 1+\frac{v}{v_*} \right) \right)

Aging Law
^^^^^^^^^

The original aging law proposed by `Dieterich (1979) <https://doi.org/10.1029/JB084iB05p02161>`_.

.. math::
   g(\phi) = 1 - \frac{v \phi}{D}

Regularized Aging Law
^^^^^^^^^^^^^^^^^^^^^

A regularization of the slip law, ensuring that for vanishingly small steady-state velocity the value of the state :math:`\phi` saturates to a finite value :math:`D / v_*` after long times instead of diverging.

.. math::
   g(\phi) = 1 - \frac{v \phi}{D} \sqrt{1 + \left(\frac{v_*}{v}\right)^2}

Slip Law
^^^^^^^^

The slip law proposed by `Ruina (1983) <https://doi.org/10.5194/npg-15-1-2008>`_.

.. math::
   g(\phi) = - \frac{v \phi}{D} \log \left( \frac{v \phi}{D} \right)

Exponential parametrization
^^^^^^^^^^^^^^^^^^^^^^^^^^^

The same aging law, but integrated in terms of :math:`\Phi = \log(v_0 \phi / D)` instead of :math:`\phi` so that the state variable stays strictly positive under an explicit update. The evolution law reads

.. math::
   \dot{\Phi} = \frac{v_0}{D} e^{-\Phi} - \frac{v}{D}

and :math:`\phi = e^{\Phi} D / v_0` is recovered after each update. It is selected with :cpp:func:`initExpStateEvolution <RateAndStateLaw::initExpStateEvolution>`.

Hybrid law
^^^^^^^^^^

This law keeps the aging law but switches the update of :math:`\phi` depending on the value of :math:`v \phi / D`. When :math:`v \phi / D < 1` the usual explicit increment is used:

.. math::
   g(\phi) = 1 - \frac{v \phi}{D}

When :math:`v \phi / D \geq 1` the increment is applied in logarithmic form

.. math::
   \phi^{n+1} = \phi^n \exp \left( \frac{\Delta t}{\phi^n} \left( 1 - \frac{v \phi^n}{D} \right) \right)

which cannot drive :math:`\phi` negative and matches the aging law to first order. It is selected with :cpp:func:`initHybridStateEvolution <RateAndStateLaw::initHybridStateEvolution>`.

Choosing a state evolution law
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The three selectors above integrate the same aging law; they only differ in how :math:`\dot\phi` is discretized, hence in the property they preserve:

* :cpp:func:`initStateEvolution <RateAndStateLaw::initStateEvolution>` (classic): reference explicit Euler update, identical to the historical cRacklet results. This update can produce :math:`\phi \leq 0` when :math:`v \Delta t / D` is large, in which case the state equation is sub-stepped internally (see below). Use it to reproduce or compare with existing results.
* :cpp:func:`initHybridStateEvolution <RateAndStateLaw::initHybridStateEvolution>`: aging law below :math:`v\phi/D = 1` and logarithmic update above, so :math:`\phi` stays strictly positive for any :math:`\Delta t` without internal sub-stepping. It is the recommended default for fast slip (rupture, high-velocity pulses) and for long simulations in which sub-stepping would be frequent.
* :cpp:func:`initExpStateEvolution <RateAndStateLaw::initExpStateEvolution>`: explicit Euler on :math:`\Phi = \log(v_0 \phi / D)`, also strictly positive for any :math:`\Delta t` (:math:`v_0` is the reference velocity given to the constructor). Prefer it when :math:`\phi` becomes very small compared to :math:`D/v_0`, where an update directly on :math:`\phi` loses relative accuracy.

The three discretizations converge to the same solution when :math:`\Delta t \to 0`; the choice only affects robustness at a finite time step.

Internal time-step refinement
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

When the explicit state update would make :math:`\phi` non-positive, the state equation is integrated with an internal number of sub-steps that is doubled until every point stays positive. Only this internal step is refined: the simulation time step :math:`\Delta t` and the output times are unchanged. Refinement is done per element in the imposed-velocity path (:cpp:func:`computeNextAverageVelocity <RateAndStateLaw::computeNextAverageVelocity>`) and over the whole interface in :cpp:func:`updateInterfaceConditions <RateAndStateLaw::updateInterfaceConditions>`; the simulation aborts if more than :math:`2^5` (resp. :math:`2^8`) doublings are required.

Custom interface law
--------------------

If you want to use a constitutive law that is not implemented in cRacklet, you will need to code it in C++. Please consider creating a merge request for your contribution in GitLab with appropriate documentation if you think that the constitutive behavior you implemented could be used by the community.


If you want to add an evolution law or a friction law that is part of the rate and state framework (depends on a state variable and the sliding velocity), you can define a simple *Struct* as done in the file *rate_and_state_formulations.hh*.

Adding a rate and state evolution law
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

For an evolution law, you need to define the evolution law :math:`g(\phi)` as the operator () and the evaluation of :math:`g(\phi)` in steady state as the method getSteadyState. In addition, you will need to create an initialization function for the class :cpp:class:`RateAndStateLaw <RateAndStateLaw>` that allocates a shared pointer to an object of your new "struct" (should be similar to :cpp:func:`initStateEvolution <RateAndStateLaw::initStateEvolution>`).

Adding a rate and state friction law
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

For a friction law, you need to define the term of the friction law that depends on the state alone (a logarithm of :math:`\phi`) as the method stateLog, the friction law :math:`f(v,\phi)`, computed from the velocity and that term, as the method frictionAtStateLog, the derivative of the friction coefficient with respect to the velocity :math:`\partial f(v,\phi) / \partial v`, from the same two values, as the method tangentAtStateLog, the derivative of the steady-state friction coefficient with respect to the steady velocity :math:`\partial f(v_{ss}) / \partial v_{ss}` as the method getSteadyTangent, and a method that computes the state value satisfying steady state as getStableState. The Newton solver computes stateLog once per solve, since the state does not change during the iterations, and calls the two others at every iteration. The operator () and the method getTangent, which give the friction coefficient and its derivative from the state itself, are built from these methods and cannot be overridden: a friction law that defines either fails to compile.
In addition, an initialization function for the class :cpp:class:`RateAndStateLaw <RateAndStateLaw>` that allocates a shared pointer to an object of your new "struc" should be defined, similarly to :cpp:func:`initStandardFormulation <RateAndStateLaw::initStandardFormulation>`.

To create the interface itself, you should create a new entry in the enum :cpp:enum:`FractureLawType <FractureLawType>` with your new law, and create a templated version of the method :cpp:func:`createUniformInterface <Interfacer::createUniformInterface>` and :cpp:func:`createHeterogeneousInterface <Interfacer::createHeterogeneousInterface>` for the class :cpp:class:`Interfacer`. 

Creating a custom constitutive law
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

If you want to define a constitutive law that is neither a cohesive law (strength depends only on opening) nor is defined in the rate and state framework (friction depends on velocity and a state variable), you will need to create a new class. This class should inherit from :cpp:class:`InterfaceLaw` and you need to define the following method:

- :cpp:func:`initInterfaceConditions <InterfaceLaw::initInterfaceConditions>`: computes the interface fields for the initial conditions.
- :cpp:func:`updateInterfaceConditions <InterfaceLaw::updateInterfaceConditions>`: computes the interface fields after the displacement has been updated according to the explicit time stepping and the dynamic stresses computed based on the displacement history.
- :cpp:func:`restart <InterfaceLaw::restart>`: save or load the fields required to restart a simulation. This should only concern additional fields used for the constitutive behavior implemented, as the displacement and velocity fields are handled by the mother class.

To solve for the interface fields, you can take inspiration from the classes :cpp:class:`CohesiveLaw` or :cpp:class:`RateAndStateLaw`.
With the class :cpp:class:`CohesiveLaw`, the system is well defined and the velocity is directly expressed in terms of the loading, the dynamic stresses and the material parameters. The normal and shear velocities are computed independently. The strength of the interface has to be evaluated against the stress to assess if interface opening is occuring.
The :cpp:class:`RateAndStateLaw` however uses an iterative Newton-Raphson procedure to find the value of the velocity and the state variable to satisfy that the interfacial stress is always equal to the strength.

To create the interface itself, you should create a new entry in the enum :cpp:enum:`FractureLawType <FractureLawType>` with your new law, and create a templated version of the method :cpp:func:`createUniformInterface <Interfacer::createUniformInterface>` and :cpp:func:`createHeterogeneousInterface <Interfacer::createHeterogeneousInterface>` for the class :cpp:class:`Interfacer`.
