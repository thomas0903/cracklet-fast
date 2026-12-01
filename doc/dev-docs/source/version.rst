Versions
========

v1.0.0
------

v2.0.0
------

New features
^^^^^^^^^^^^

Slip-weakening interface laws
"""""""""""""""""""""""""""""

Several new slip-weakening laws have been added to extend the range of available frictional behaviors. These include a dual slip-weakening law with two linear weakening stages, a multilinear law allowing for multiple weakening stages, a slip weakening–restrengthening law that captures healing behavior, and an exponential slip-weakening law. 

Updating v1.0.0 code to v2.0.0
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Slip-weakening interface laws
"""""""""""""""""""""""""""""

As of the latest update, the linear slip-weakening law is now implemented under a new, streamlined interface using ``_coupled_cohesive`` in conjunction with ``cohesive_law.initRegularFormulation()``. This implementation is functionally equivalent to the previous ``_linear_coupled_cohesive`` formulation.

To maintain backward compatibility, the old ``_linear_coupled_cohesive`` identifier has not been removed, and existing code using it will continue to work as before.

To update your linear slip-weakening code to the new formulation::

    CohesiveLawAll& cohesive_law = dynamic_cast<CohesiveLawAll&>((model->getInterfaceLaw()));
    cohesive_law.initRegularFormulation();





