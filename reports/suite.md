# CalculiX regression report

| metric | count |
|--------|------:|
| cases | 642 |
| passed | 222 |
| failed | 202 |
| unsupported | 101 |
| errors | 117 |

| case | status | deviations |
|------|--------|-----------:|
| achtel2 | fail | 1 |
| achtel29 | fail | 1 |
| achtel9 | fail | 1 |
| achtelc | pass | 0 |
| achtelcas | fail | 1 |
| achteld | pass | 0 |
| achtelg | pass | 0 |
| achtelp | pass | 0 |
| acou1 | unsupported: modal heat transfer (*HEAT TRANSFER, FREQUENCY/MODAL DYNAMIC) | 0 |
| acou2 | unsupported: modal heat transfer (*HEAT TRANSFER, FREQUENCY/MODAL DYNAMIC) | 0 |
| acou3 | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: singular system: zero or negative pivot at reduced dof 0 | 0 |
| acou4 | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: element error: invalid elastic/expansion data for material 'EL': invalid elastic tensor: the stiffness tensor is zero or non-finite | 0 |
| acou5 | fail | 3 |
| acouquad | error: ccx-rs exceeded the per-case timeout of 1200 s | 0 |
| aircolumn | unsupported: modal heat transfer (*HEAT TRANSFER, FREQUENCY/MODAL DYNAMIC) | 0 |
| anipla | fail | 1 |
| anipla2 | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: nonlinear increment 1/18 did not converge in 50 iterations (residual 5.659522418710594e-6) | 0 |
| anipla3 | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: nonlinear increment 1/18 did not converge in 50 iterations (residual 5.6592337944749715e-6) | 0 |
| anipla4 | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: nonlinear increment 1/18 did not converge in 50 iterations (residual 5.659522418710594e-6) | 0 |
| anipla5 | unsupported: material 'EL' uses *CREEP User (only NORTON is implemented) | 0 |
| anipla_nl_dy_exp | unsupported: material nonlinearity in a Dynamic step is not implemented | 0 |
| anipla_nl_dy_imp | unsupported: material nonlinearity in a Dynamic step is not implemented | 0 |
| anipla_nl_st | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: nonlinear increment 1/13 did not converge in 50 iterations (residual 2.27778436420947e-5) | 0 |
| aniso | pass | 0 |
| artery1 | pass | 0 |
| artery2 | pass | 0 |
| artery3 | pass | 0 |
| artery4 | pass | 0 |
| artery5 | pass | 0 |
| ax6 | fail | 1 |
| ax6ht | pass | 0 |
| axial | fail | 8 |
| axiplane | pass | 0 |
| axrad | fail | 1029 |
| axrad2 | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: heat transfer failed: invalid film coefficient for element 18: -1: invalid film coefficient for element 18: -1 | 0 |
| b31 | fail | 488 |
| b31nodthi | fail | 296 |
| ball | unsupported: contact in a Dynamic step is not implemented (only the explicit dynamic driver has a contact force) | 0 |
| beam10p | pass | 0 |
| beam10psmooth | fail | 42 |
| beam20p | pass | 0 |
| beam20t | fail | 4177 |
| beam8b | unsupported: procedure Buckle is not implemented | 0 |
| beam8f | missing reference | 0 |
| beam8p | pass | 0 |
| beam8p_mpc | pass | 0 |
| beam8pjc | unsupported: material nonlinearity in a Dynamic step is not implemented | 0 |
| beam8t | pass | 0 |
| beam_sens_freq_coord1 | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: invalid *SENSITIVITY: no previous *STATIC step with results | 0 |
| beam_sens_freq_coord2 | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: element error: *DESIGN RESPONSE EIGENFREQUENCY needs a preceding *FREQUENCY step; its sensitivity is not implemented yet | 0 |
| beam_sens_freq_coord3 | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: element error: *DESIGN RESPONSE EIGENFREQUENCY needs a preceding *FREQUENCY step; its sensitivity is not implemented yet | 0 |
| beam_sens_ps13 | fail | 222 |
| beam_sens_stress_coord1 | fail | 1 |
| beam_sens_stress_coord1_explicit | fail | 1 |
| beam_sens_stress_coord1_implicit | fail | 1 |
| beam_sens_stress_coord2 | fail | 1 |
| beamabq | unsupported: material 'ABAQUS' uses *USER MATERIAL 'umat_abaqus.f (ABAQUS user material)', which needs an external or unported routine | 0 |
| beamabqnl | unsupported: material 'ABAQUSNL' uses *USER MATERIAL 'umat_abaqusnl.f (ABAQUS NLGEOM user material)', which needs an external or unported routine | 0 |
| beamb | unsupported: procedure Buckle is not implemented | 0 |
| beamb2 | unsupported: procedure Buckle is not implemented | 0 |
| beamcom | fail | 162 |
| beamcontact | fail | 1 |
| beamcr | fail | 1 |
| beamcr2 | unsupported: material 'ANISO_CREEP' uses *USER MATERIAL 'umat_aniso_creep.f (external creep/ucreep subroutine)', which needs an external or unported routine | 0 |
| beamcr3 | fail | 76 |
| beamcr4 | unsupported: material 'EL' uses *CREEP User (only NORTON is implemented) | 0 |
| beamd | pass | 0 |
| beamd2 | pass | 0 |
| beamd3 | pass | 0 |
| beamdelay | fail | 1568 |
| beamdy1 | missing reference | 0 |
| beamdy10 | missing reference | 0 |
| beamdy10bm | missing reference | 0 |
| beamdy10dd | missing reference | 0 |
| beamdy11 | missing reference | 0 |
| beamdy12 | missing reference | 0 |
| beamdy13 | missing reference | 0 |
| beamdy14 | missing reference | 0 |
| beamdy15 | missing reference | 0 |
| beamdy16 | missing reference | 0 |
| beamdy17 | missing reference | 0 |
| beamdy18 | missing reference | 0 |
| beamdy19 | missing reference | 0 |
| beamdy2 | missing reference | 0 |
| beamdy20 | fail | 7 |
| beamdy3 | missing reference | 0 |
| beamdy4 | missing reference | 0 |
| beamdy5 | missing reference | 0 |
| beamdy6 | missing reference | 0 |
| beamdy7 | missing reference | 0 |
| beamdy7bm | missing reference | 0 |
| beamdy8 | missing reference | 0 |
| beamdy9 | missing reference | 0 |
| beamdynamic | fail | 1 |
| beamdynamic2 | missing reference | 0 |
| beamequset | pass | 0 |
| beamexpdy1 | fail | 2 |
| beamf | fail | 4896 |
| beamf2 | missing reference | 0 |
| beamf3 | fail | 6579 |
| beamf3submodel | fail | 253 |
| beamf4 | fail | 2 |
| beamfrdread | unsupported: temperature field read from FRD (*TEMPERATURE, FILE=) | 0 |
| beamfsh1 | missing reference | 0 |
| beamfsms | fail | 5460 |
| beamfstrucdamp | missing reference | 0 |
| beamfsubmodel | fail | 108 |
| beamfsuper | fail | 5 |
| beamft | unsupported: thermal expansion in a Frequency step is not implemented | 0 |
| beamheatplas | unsupported: procedure CoupledTemperatureDisplacement is not implemented | 0 |
| beamhf | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: unsupported nonlinear model for element 1: material 'HY': material 'HY' has no *ELASTIC definition | 0 |
| beamhtbf | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: invalid load: element 28: body heat flux (*DFLUX,BF) is not supported by the heat driver | 0 |
| beamhtbo | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: heat transfer failed: singular heat-transfer matrix: zero pivot 0.000e0 at node 261; check that every free node is connected to an element and that at least one temperature is prescribed: singular heat-transfer matrix: zero pivot 0.000e0 at node 261; check that every free node is connected to an element and that at least one temperature is prescribed | 0 |
| beamhtcr | fail | 1 |
| beamhtcr2 | fail | 1 |
| beamhtfc | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: singular system: zero or negative pivot at reduced dof 0 | 0 |
| beamhtfc2 | error: restart writer 'beamhtfc.inp' exited with exit status: 1: ccx-rs: error: solution failed: singular system: zero or negative pivot at reduced dof 0 | 0 |
| beamhtfcaero | fail | 1 |
| beamhtfcaerothne | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: singular system: zero or negative pivot at reduced dof 0 | 0 |
| beamhtfcnu | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: singular system: zero or negative pivot at reduced dof 0 | 0 |
| beamidset | pass | 0 |
| beamimpdy1 | fail | 1 |
| beamimpdy1nodirect | fail | 1 |
| beamimpdy2 | fail | 2 |
| beamlin | pass | 0 |
| beammix | fail | 270 |
| beammpc | fail | 2 |
| beammr | fail | 3938 |
| beammrco | fail | 3940 |
| beammrlin | fail | 3121 |
| beammrlin_diff | unsupported: element type DCOUP3D | 0 |
| beammrlin_same | unsupported: element type DCOUP3D | 0 |
| beammrlinx_diff | unsupported: element type DCOUP3D | 0 |
| beammrlinx_same | unsupported: element type DCOUP3D | 0 |
| beamnh | fail | 922 |
| beamnld | pass | 0 |
| beamnldy | unsupported: geometric nonlinearity in a Dynamic step is not implemented | 0 |
| beamnldye | unsupported: geometric nonlinearity in a Dynamic step is not implemented | 0 |
| beamnldye2 | unsupported: geometric nonlinearity in a Dynamic step is not implemented | 0 |
| beamnldye20 | unsupported: geometric nonlinearity in a Dynamic step is not implemented | 0 |
| beamnldyems | unsupported: geometric nonlinearity in a Dynamic step is not implemented | 0 |
| beamnldyeortho | unsupported: geometric nonlinearity in a Dynamic step is not implemented | 0 |
| beamnldynodirect | unsupported: geometric nonlinearity in a Dynamic step is not implemented | 0 |
| beamnldyp | unsupported: material nonlinearity in a Dynamic step is not implemented | 0 |
| beamnldype | unsupported: material nonlinearity in a Dynamic step is not implemented | 0 |
| beamnlmpc | pass | 0 |
| beamnlp | pass | 0 |
| beamnlptp | fail | 1 |
| beamnlt | fail | 4 |
| beamnoan | pass | 0 |
| beamog | fail | 487 |
| beamp | pass | 0 |
| beamp1rotate | pass | 0 |
| beamp2 | pass | 0 |
| beamp2rotate | fail | 1844 |
| beamp2stage | pass | 0 |
| beamp3 | fail | 13 |
| beamp_ciarlet | pass | 0 |
| beamp_huge_expansion | fail | 275 |
| beampd | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: element error: nonlinear iteration failed: non-finite value in the line-search trial state | 0 |
| beampdepmpc | pass | 0 |
| beamperror | fail | 36 |
| beampfix | pass | 0 |
| beampic | fail | 129 |
| beampik | fail | 1760 |
| beampis | pass | 0 |
| beampiso | fail | 291 |
| beampiso2 | error: ccx-rs exceeded the per-case timeout of 1200 s | 0 |
| beampisof | unsupported: material nonlinearity in a Frequency step is not implemented | 0 |
| beampkin | fail | 462 |
| beampl | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: unsupported nonlinear model for element 1: material 'HY': material 'HY' has no *ELASTIC definition | 0 |
| beamplane | fail | 1 |
| beampo1 | pass | 0 |
| beampo2 | pass | 0 |
| beampo3 | fail | 1286 |
| beampo4 | fail | 1 |
| beampo5 | fail | 1 |
| beampo6 | fail | 733 |
| beamprand | unsupported: random response (*ROBUST DESIGN) | 0 |
| beamprb | fail | 532 |
| beamprot | pass | 0 |
| beampset | pass | 0 |
| beampsuper | fail | 1 |
| beampsuper2 | pass | 0 |
| beampt | fail | 256 |
| beamptied1 | pass | 0 |
| beamptied1noadjust | pass | 0 |
| beamptied2 | pass | 0 |
| beamptied3 | unsupported: element/contact birth and death (*MODEL CHANGE) (*MODEL CHANGE) | 0 |
| beamptied4 | unsupported: contact in a Frequency step is not implemented | 0 |
| beamptied5 | unsupported: contact in a Frequency step is not implemented | 0 |
| beamptied6 | unsupported: contact in a Frequency step is not implemented | 0 |
| beamptied7 | missing reference | 0 |
| beamptrans | pass | 0 |
| beamrb | fail | 2117 |
| beamrb2 | fail | 1 |
| beamread | fail | 1200 |
| beamread2 | fail | 1200 |
| beamread3 | unsupported: restart companion 'beamwrite3.inp' is itself unsupported: geometric nonlinearity in a Dynamic step is not implemented | 0 |
| beamread4 | fail | 1581 |
| beamstraight | fail | 1836 |
| beamt | pass | 0 |
| beamt2 | pass | 0 |
| beamt3 | fail | 36 |
| beamt4 | fail | 614 |
| beamt6 | unsupported: procedure CoupledTemperatureDisplacement is not implemented | 0 |
| beamth | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: heat transfer failed: singular heat-transfer matrix: zero pivot 0.000e0 at node 261; check that every free node is connected to an element and that at least one temperature is prescribed: singular heat-transfer matrix: zero pivot 0.000e0 at node 261; check that every free node is connected to an element and that at least one temperature is prescribed | 0 |
| beamtor | fail | 319 |
| beamu | pass | 0 |
| beamuamp | fail | 3359 |
| beamwrite | pass | 0 |
| beamwrite2 | pass | 0 |
| beamwrite3 | unsupported: geometric nonlinearity in a Dynamic step is not implemented | 0 |
| bifur | pass | 0 |
| bolt | error: ccx-rs exited with exit status: 1: ccx-rs: warning: *CONTACT PAIR on a 1-D/2-D model: using the equivalent-element path instead of the expanded-solid formulation ccx-rs: error: solution failed: nonlinear increment 1/1 did not converge in 50 iterations (residual 6.560575354174564e-7) | 0 |
| boxprofile | fail | 851 |
| boxprofile2 | pass | 0 |
| branch1 | pass | 0 |
| branch2 | pass | 0 |
| branchjoint1 | pass | 0 |
| branchjoint2 | pass | 0 |
| branchjoint3 | pass | 0 |
| branchjoint4 | pass | 0 |
| branchliquid | pass | 0 |
| branchsplit1 | pass | 0 |
| branchsplit2 | pass | 0 |
| branchsplit3 | pass | 0 |
| c3d15 | pass | 0 |
| c3d6 | pass | 0 |
| capacitor | pass | 0 |
| carbonseal | pass | 0 |
| centheat1 | pass | 0 |
| changecontacttype1 | unsupported: step change of contact type (*CHANGE CONTACT TYPE) (*CHANGE CONTACT TYPE) | 0 |
| changecontacttype2 | unsupported: step change of contact type (*CHANGE CONTACT TYPE) (*CHANGE CONTACT TYPE) | 0 |
| changefric | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: nonlinear increment 3/3 did not converge in 50 iterations (residual 1.2067312926083626e0) | 0 |
| changesolidsection | pass | 0 |
| changesurfbeh | fail | 1 |
| channel1 | pass | 0 |
| channel10 | pass | 0 |
| channel11 | pass | 0 |
| channel12 | pass | 0 |
| channel13 | pass | 0 |
| channel14 | pass | 0 |
| channel14a | pass | 0 |
| channel15 | pass | 0 |
| channel16 | pass | 0 |
| channel2 | pass | 0 |
| channel2a | pass | 0 |
| channel3 | pass | 0 |
| channel4 | pass | 0 |
| channel5 | pass | 0 |
| channel6 | pass | 0 |
| channel7 | pass | 0 |
| channel8 | pass | 0 |
| channel9 | pass | 0 |
| channelcbs | unsupported: *CFD, SHALLOW WATER: shallow-water CFD is not implemented | 0 |
| channeljoint1 | pass | 0 |
| channeljoint1a | fail | 1 |
| channeljoint2 | pass | 0 |
| channeljoint3 | fail | 11 |
| chanson1 | error: ccx-rs exceeded the per-case timeout of 1200 s | 0 |
| characteristic | pass | 0 |
| circ10dload | fail | 1 |
| circ10p | fail | 1 |
| circ10pcent | fail | 1 |
| circ10pnl | fail | 7 |
| circ11p | unsupported: mesh refinement (*USE REFINED MESH) (*USE REFINED MESH) | 0 |
| concretebeam | fail | 3639 |
| contact1 | pass | 0 |
| contact10 | fail | 1 |
| contact11 | unsupported: element type B32R in a nonlinear/material/thermal/contact step (the nonlinear driver supports continuum C3D/CPS/CPE/CAX and point elements) | 0 |
| contact12 | fail | 2 |
| contact13 | unsupported: element/contact birth and death (*MODEL CHANGE) (*MODEL CHANGE) | 0 |
| contact14 | unsupported: element/contact birth and death (*MODEL CHANGE) (*MODEL CHANGE) | 0 |
| contact15 | pass | 0 |
| contact15lin | pass | 0 |
| contact16 | pass | 0 |
| contact17 | pass | 0 |
| contact18 | pass | 0 |
| contact19 | pass | 0 |
| contact2 | unsupported: element/contact birth and death (*MODEL CHANGE) (*MODEL CHANGE) | 0 |
| contact3 | pass | 0 |
| contact4 | pass | 0 |
| contact4_mortar | pass | 0 |
| contact4bad | error: ccx-rs exited with exit status: 1: ccx-rs: warning: expanded-solid solve failed (singular system: zero or negative pivot at reduced dof 291); falling back to the equivalent-element path ccx-rs: error: solution failed: singular system: zero or negative pivot at reduced dof 291 | 0 |
| contact4badnl | error: ccx-rs exited with exit status: 1: ccx-rs: warning: expanded-solid solve failed (element type C3D10: non-positive Jacobian determinant -0.01517879985642793); falling back to the equivalent-element path ccx-rs: error: solution failed: unsupported nonlinear model for element 109: element type S8 has no total-Lagrangian formulation in the nonlinear driver (supported: C3D*, CPS*, CPE*, CAX*; point elements are linear) | 0 |
| contact4tet | error: ccx-rs exited with exit status: 1: ccx-rs: warning: expanded-solid solve failed (singular system: zero or negative pivot at reduced dof 882); falling back to the equivalent-element path ccx-rs: error: solution failed: singular system: zero or negative pivot at reduced dof 495 | 0 |
| contact4tetrefine | error: ccx-rs exited with exit status: 1: ccx-rs: warning: expanded-solid solve failed (singular system: zero or negative pivot at reduced dof 882); falling back to the equivalent-element path ccx-rs: error: solution failed: singular system: zero or negative pivot at reduced dof 495 | 0 |
| contact5 | pass | 0 |
| contact6 | pass | 0 |
| contact7 | unsupported: contact heat transfer (*GAP CONDUCTANCE) (*GAP CONDUCTANCE) | 0 |
| contact8 | unsupported: contact heat transfer (*GAP CONDUCTANCE) (*GAP CONDUCTANCE) | 0 |
| contact9 | unsupported: contact heat transfer (*GAP CONDUCTANCE) (*GAP CONDUCTANCE) | 0 |
| contactdeleteelement | unsupported: element/contact birth and death (*MODEL CHANGE) (*MODEL CHANGE) | 0 |
| contactenergy | fail | 1 |
| contdamp1 | unsupported: contact in a Dynamic step is not implemented (only the explicit dynamic driver has a contact force) | 0 |
| contdamp2 | unsupported: contact in a Dynamic step is not implemented (only the explicit dynamic driver has a contact force) | 0 |
| contdamp3 | unsupported: contact in a Dynamic step is not implemented (only the explicit dynamic driver has a contact force) | 0 |
| cou2d | pass | 0 |
| coucyl | pass | 0 |
| coucylcent | pass | 0 |
| coucylcent2 | fail | 10 |
| coucylcentcomp | unsupported: *CFD, COMPRESSIBLE: compressible CFD is not implemented (incompressible solver only) | 0 |
| coucylcomp | unsupported: *CFD, COMPRESSIBLE: compressible CFD is not implemented (incompressible solver only) | 0 |
| couette1 | pass | 0 |
| couette2 | pass | 0 |
| couette5 | pass | 0 |
| coupling1 | pass | 0 |
| coupling10 | fail | 6 |
| coupling11 | pass | 0 |
| coupling12 | pass | 0 |
| coupling13 | fail | 617 |
| coupling14 | fail | 822 |
| coupling1_set | pass | 0 |
| coupling2 | pass | 0 |
| coupling3 | fail | 3 |
| coupling6 | pass | 0 |
| coupling7 | fail | 13 |
| coupling8 | pass | 0 |
| coupling9 | pass | 0 |
| couseg | pass | 0 |
| couseg2 | error: ccx-rs exited with exit status: 1: ccx-rs: error: cyclic symmetry conversion failed: invalid multi-point constraint: *TIE 'T1': cyclic symmetry: cyclic symmetry needs at least one sector, got 0 | 0 |
| couseg3 | unsupported: *CFD, COMPRESSIBLE: compressible CFD is not implemented (incompressible solver only) | 0 |
| cousegcomp | unsupported: *CFD, COMPRESSIBLE: compressible CFD is not implemented (incompressible solver only) | 0 |
| crackIIcum | unsupported: material 'CRACK' uses *USER MATERIAL 'CRACK', which has no embedded CalculiX routine; an external user material subroutine is required | 0 |
| crackIIcumhcf | unsupported: material 'CRACK' uses *USER MATERIAL 'CRACK', which has no embedded CalculiX routine; an external user material subroutine is required | 0 |
| crackIIcumhcf2 | unsupported: material 'CRACK' uses *USER MATERIAL 'CRACK', which has no embedded CalculiX routine; an external user material subroutine is required | 0 |
| crackIIint | unsupported: material 'CRACK' uses *USER MATERIAL 'CRACK', which has no embedded CalculiX routine; an external user material subroutine is required | 0 |
| crackIIinta | unsupported: material 'CRACK' uses *USER MATERIAL 'CRACK', which has no embedded CalculiX routine; an external user material subroutine is required | 0 |
| crossley6 | pass | 0 |
| cube2 | pass | 0 |
| cubef2f1 | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: element error: nonlinear iteration failed: singular tangent matrix at iteration 1 | 0 |
| cubef2f2 | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: element error: nonlinear iteration failed: singular tangent matrix at iteration 1 | 0 |
| cubef2f3 | pass | 0 |
| cubenewt | unsupported: Newton gravity (*PHYSICAL CONSTANTS, NEWTON GRAVITY) | 0 |
| cubes | fail | 1 |
| cubesmortar | fail | 1 |
| cubesmortar2 | fail | 1 |
| cubespring | fail | 877 |
| cycliccontact | error: ccx-rs exceeded the per-case timeout of 1200 s | 0 |
| cyl | fail | 1969 |
| dam | fail | 991 |
| damage1 | pass | 0 |
| damage2 | pass | 0 |
| dashpot1 | missing reference | 0 |
| dashpot2 | missing reference | 0 |
| dashpot3 | missing reference | 0 |
| dashpot5 | pass | 0 |
| dashpot6 | pass | 0 |
| disconnect | fail | 84 |
| disk2 | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: singular system: zero or negative pivot at reduced dof 87 | 0 |
| dist | fail | 20 |
| distcoup | unsupported: element type DCOUP3D | 0 |
| distcoup2 | unsupported: element type DCOUP3D | 0 |
| distcoupspring | unsupported: element type DCOUP3D | 0 |
| dloadlin20f | missing reference | 0 |
| dloadlinI | fail | 1 |
| dloadlinIf | missing reference | 0 |
| dyncube | pass | 0 |
| dyncubeexp | pass | 0 |
| edgeload | fail | 17203 |
| equrem1 | fail | 81 |
| equrem2 | fail | 23 |
| equrem3 | fail | 23 |
| equrem4 | fail | 1 |
| freq_test | fail | 5 |
| fricloop | fail | 1 |
| friction1 | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: nonlinear increment 1/1 did not converge in 50 iterations (residual 1.9027078094317073e-4) | 0 |
| friction2 | fail | 1 |
| friction3 | fail | 1 |
| fullseg | error: ccx-rs exited with exit status: 1: ccx-rs: error: cyclic symmetry conversion failed: invalid multi-point constraint: *TIE 'T1': cyclic symmetry pairing incomplete: 91 dependent node(s) have no counterpart (first: Some(46)) | 0 |
| furnace | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: singular system: zero or negative pivot at reduced dof 0 | 0 |
| gap | pass | 0 |
| gap2 | pass | 0 |
| gaspipe-cfd-pressure | pass | 0 |
| gaspipe-fanno10 | pass | 0 |
| gaspipe-fanno8-oil | pass | 0 |
| gaspipe-fanno9 | pass | 0 |
| gaspipe1 | pass | 0 |
| gaspipe1-oil | pass | 0 |
| gaspipe11 | pass | 0 |
| gaspipe12 | pass | 0 |
| gaspipe13 | pass | 0 |
| gaspipe14 | pass | 0 |
| gaspipe15 | pass | 0 |
| gaspipe2 | pass | 0 |
| gaspipe3 | pass | 0 |
| gaspipe4 | pass | 0 |
| gaspipe5 | pass | 0 |
| gaspipe6 | pass | 0 |
| gaspipe7 | pass | 0 |
| gaspipe8 | pass | 0 |
| gaspipe8-cfd-massflow | pass | 0 |
| gaspipe8-cfd-pressure | pass | 0 |
| gaspipe8-cfd-pressure-split | pass | 0 |
| gaspipe8-oil | pass | 0 |
| gaspipe9 | pass | 0 |
| gaspres | pass | 0 |
| green1 | fail | 1 |
| green2 | fail | 1 |
| green3 | fail | 1 |
| green4 | fail | 1 |
| greencyc1 | fail | 2 |
| greencyc2 | fail | 2 |
| hinge | fail | 2 |
| hueeber1 | fail | 508 |
| hueeber1_mortar | fail | 508 |
| hueeber2 | fail | 505 |
| hueeber2_mortar | fail | 488 |
| hueeber3 | fail | 488 |
| hueeber3_mortar | fail | 496 |
| hueeber4 | fail | 527 |
| hueeber4_mortar | fail | 522 |
| impdyn | unsupported: geometric nonlinearity in a Dynamic step is not implemented | 0 |
| induction | unsupported: electromagnetics (*ELECTROMAGNETICS) | 0 |
| induction2 | unsupported: electromagnetics (*ELECTROMAGNETICS) | 0 |
| induction3 | unsupported: electromagnetics (*ELECTROMAGNETICS) | 0 |
| inistrain | pass | 0 |
| inistrain2 | fail | 48 |
| interface1 | error: ccx-rs exited with exit status: 1: ccx-rs: warning: expanded-solid solve failed (singular system: zero or negative pivot at reduced dof 82); falling back to the equivalent-element path ccx-rs: error: solution failed: singular system: zero or negative pivot at reduced dof 36 | 0 |
| labyrinth1fin | pass | 0 |
| labyrinthstepped | pass | 0 |
| labyrinthstraight | pass | 0 |
| largerot1 | pass | 0 |
| largerot2 | pass | 0 |
| largerot3 | pass | 0 |
| largerot4 | pass | 0 |
| largerot5 | pass | 0 |
| largerot7 | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: nonlinear increment 1/1 did not converge in 50 iterations (residual 2.2370442376085724e37) | 0 |
| leifer1 | unsupported: geometric nonlinearity in a Dynamic step is not implemented | 0 |
| leifer2 | fail | 601 |
| lin_stat_cooks_beam_128 | fail | 1 |
| lin_stat_initial_temp_condition | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: unsupported nonlinear model for element 1: element type US3 has no total-Lagrangian formulation in the nonlinear driver (supported: C3D*, CPS*, CPE*, CAX*; point elements are linear) | 0 |
| lin_stat_pres_load | fail | 1 |
| lin_stat_th_gradient | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: unsupported nonlinear model for element 1: element type US3 has no total-Lagrangian formulation in the nonlinear driver (supported: C3D*, CPS*, CPE*, CAX*; point elements are linear) | 0 |
| lin_stat_twisted_beam | fail | 1 |
| linearnet | pass | 0 |
| load1 | unsupported: element type S8 in a nonlinear/material/thermal/contact step (the nonlinear driver supports continuum C3D/CPS/CPE/CAX and point elements) | 0 |
| mass1 | pass | 0 |
| mass2 | missing reference | 0 |
| mass3 | fail | 8 |
| massflow_percent_ccx | pass | 0 |
| membrane1 | pass | 0 |
| membrane2 | pass | 0 |
| membrane3 | fail | 280 |
| metalforming | error: ccx-rs exceeded the per-case timeout of 1200 s | 0 |
| modelchel | unsupported: element/contact birth and death (*MODEL CHANGE) (*MODEL CHANGE) | 0 |
| modelchel2 | unsupported: element/contact birth and death (*MODEL CHANGE) (*MODEL CHANGE) | 0 |
| modelchel3 | unsupported: element/contact birth and death (*MODEL CHANGE) (*MODEL CHANGE) | 0 |
| moehring | pass | 0 |
| mohr1 | pass | 0 |
| mohr2 | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: nonlinear increment 1/48 did not converge in 50 iterations (residual 1.0028306660636588e-6) | 0 |
| mpcforce | pass | 0 |
| multistage | unsupported: *TIE MULTISTAGE constraints are not implemented | 0 |
| multistage_radial | unsupported: *TIE MULTISTAGE constraints are not implemented | 0 |
| networkmpc | pass | 0 |
| networkmpc2 | fail | 10 |
| oneel | pass | 0 |
| oneel20cf | pass | 0 |
| oneel20df | pass | 0 |
| oneel20df2 | pass | 0 |
| oneel20fi | pass | 0 |
| oneel20fi2 | fail | 16 |
| oneel20fi3 | fail | 265 |
| oneel20rs | fail | 1 |
| oneel8ra | pass | 0 |
| oneeltruss | fail | 30 |
| opt1 | fail | 2 |
| opt1dp | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: element error: material 'HY' has no *ELASTIC definition | 0 |
| opt2 | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: cyclic multi-point constraints involving dof 25 | 0 |
| opt3 | fail | 2 |
| patch_c3d8i | pass | 0 |
| pendel | unsupported: geometric nonlinearity in a Dynamic step is not implemented | 0 |
| pipe | pass | 0 |
| pipe2 | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: fluid: mixed network Newton did not converge in 0 iterations (residual inf) | 0 |
| pipempc1 | pass | 0 |
| pipempc2 | pass | 0 |
| pipempc3 | pass | 0 |
| piperestrictor | pass | 0 |
| planestrain | pass | 0 |
| planestrain2 | pass | 0 |
| planestress | pass | 0 |
| planestress2 | pass | 0 |
| planestress3 | pass | 0 |
| planestress3dsens | fail | 1 |
| planestress4 | fail | 70 |
| plate | fail | 1 |
| poi2dturb | fail | 200 |
| potied | unsupported: contact in a Frequency step is not implemented | 0 |
| press_expl_c3d8i | pass | 0 |
| pret1 | fail | 16 |
| pret2 | error: ccx-rs exited with exit status: 1: ccx-rs: warning: pure axisymmetric model: the exact CAX element is used instead of the fixed 2-degree sector expansion: using the equivalent-element path instead of the expanded-solid formulation ccx-rs: error: solution failed: invalid multi-point constraint: *PRE-TENSION SECTION: cannot determine the surface normal | 0 |
| pret3 | unsupported: element type DCOUP3D | 0 |
| pret3_set | unsupported: element type DCOUP3D | 0 |
| pret4 | fail | 69 |
| pret5 | error: ccx-rs exited with exit status: 1: ccx-rs: warning: *PRE-TENSION SECTION on a 1-D/2-D model: using the equivalent-element path instead of the expanded-solid formulation ccx-rs: error: solution failed: singular system: zero or negative pivot at reduced dof 2 | 0 |
| pret6 | error: ccx-rs exited with exit status: 1: ccx-rs: warning: *PRE-TENSION SECTION on a 1-D/2-D model: using the equivalent-element path instead of the expanded-solid formulation ccx-rs: error: solution failed: singular system: zero or negative pivot at reduced dof 2 | 0 |
| pret7 | error: ccx-rs exited with exit status: 1: ccx-rs: warning: *PRE-TENSION SECTION on a 1-D/2-D model: using the equivalent-element path instead of the expanded-solid formulation ccx-rs: error: solution failed: invalid multi-point constraint: *PRE-TENSION SECTION: cannot determine the surface normal | 0 |
| primaryair | pass | 0 |
| punch1 | fail | 632 |
| punch2 | fail | 632 |
| resstress1 | pass | 0 |
| resstress2 | unsupported: user-defined initial conditions (*INITIAL CONDITIONS, USER) | 0 |
| resstress3 | unsupported: user-defined initial conditions (*INITIAL CONDITIONS, USER) | 0 |
| restrictor | pass | 0 |
| restrictor-oil | pass | 0 |
| ring1 | fail | 1 |
| ring2 | fail | 1 |
| ring3 | unsupported: procedure CoupledTemperatureDisplacement is not implemented | 0 |
| ring4 | unsupported: procedure CoupledTemperatureDisplacement is not implemented | 0 |
| ringfcontact1 | unsupported: element/contact birth and death (*MODEL CHANGE) (*MODEL CHANGE) | 0 |
| ringfcontact2 | unsupported: contact in a Frequency step is not implemented | 0 |
| ringfcontact3 | unsupported: contact in a Frequency step is not implemented | 0 |
| ringfcontact4 | unsupported: contact in a Frequency step is not implemented | 0 |
| ringfcontact5 | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: conflicting multi-point constraints for dof 1047 | 0 |
| rot1 | fail | 8 |
| rot2 | fail | 6 |
| rot3 | fail | 16 |
| rot4 | fail | 424 |
| rotor | missing reference | 0 |
| rotor2 | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: element error: nonlinear iteration failed: singular tangent matrix at iteration 1 | 0 |
| rotor3 | missing reference | 0 |
| rotpipe1 | pass | 0 |
| rotpipe2 | pass | 0 |
| rotpipe3 | pass | 0 |
| rotpipe3inv | pass | 0 |
| rotpipe4 | pass | 0 |
| rotpipe5 | pass | 0 |
| rotpipe6 | pass | 0 |
| rotpipe7 | pass | 0 |
| rotpipeu | pass | 0 |
| sc123 | fail | 2 |
| sc123creep | fail | 1 |
| scheibe | fail | 1 |
| scheibe2f2f | fail | 2032 |
| scheibe2n2f | fail | 2096 |
| scheibejc | unsupported: material nonlinearity in a Dynamic step is not implemented | 0 |
| section | fail | 1754 |
| section4 | error: ccx-rs exited with exit status: 1: ccx-rs: warning: 1-D/2-D expansion failed (node 1: section thickness is not positive); using the equivalent-element path ccx-rs: error: solution failed: unsupported nonlinear model for element 1: element type B32 has no total-Lagrangian formulation in the nonlinear driver (supported: C3D*, CPS*, CPE*, CAX*; point elements are linear) | 0 |
| segdyn | missing reference | 0 |
| segment | fail | 2 |
| segment1 | fail | 551 |
| segment2 | pass | 0 |
| segmentbeam | missing reference | 0 |
| segmentbeam2 | missing reference | 0 |
| segmentf | pass | 0 |
| segmentface | missing reference | 0 |
| segmentlintemp | fail | 160 |
| segmentm | pass | 0 |
| segmentmass | missing reference | 0 |
| segmentnum | missing reference | 0 |
| segmentsmooth | fail | 1584 |
| segmentsmooth2 | fail | 4714 |
| segmentsmooth3 | fail | 1603 |
| segmentsuper | missing reference | 0 |
| segmenttemp | unsupported: thermal expansion in a Frequency step is not implemented | 0 |
| segmenttet | error: ccx-rs exited with exit status: 1: ccx-rs: error: cyclic symmetry conversion failed: invalid multi-point constraint: *TIE 'T1': cyclic symmetry pairing incomplete: 276 dependent node(s) have no counterpart (first: Some(36)) | 0 |
| segmenttetsms | error: ccx-rs exited with exit status: 1: ccx-rs: error: cyclic symmetry conversion failed: invalid multi-point constraint: *TIE 'T1': cyclic symmetry pairing incomplete: 276 dependent node(s) have no counterpart (first: Some(36)) | 0 |
| segmentunsmooth | fail | 2056 |
| segststate | missing reference | 0 |
| sens3d | fail | 5 |
| sens_disp_orien | fail | 124 |
| sens_disp_orien_nlgeom | fail | 124 |
| sens_freq_disp_cyc_explicit | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: element error: *DESIGN RESPONSE EIGENFREQUENCY needs a preceding *FREQUENCY step; its sensitivity is not implemented yet | 0 |
| sens_freq_disp_cyc_implicit | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: element error: *DESIGN RESPONSE EIGENFREQUENCY needs a preceding *FREQUENCY step; its sensitivity is not implemented yet | 0 |
| sens_freq_orien | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: invalid *SENSITIVITY: no previous *STATIC step with results | 0 |
| sens_modalstress | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: invalid *SENSITIVITY: no previous *STATIC step with results | 0 |
| sensitivity_I | pass | 0 |
| sensitivity_V | fail | 2 |
| sensitivity_VI | fail | 3 |
| sensitivity_VII | pass | 0 |
| shell1 | fail | 766 |
| shell1lin | fail | 1 |
| shell2 | fail | 299 |
| shell3 | pass | 0 |
| shell4 | fail | 1 |
| shell5 | fail | 541 |
| shell5a | unsupported: geometric nonlinearity in a Dynamic step is not implemented | 0 |
| shell5b | unsupported: geometric nonlinearity in a Dynamic step is not implemented | 0 |
| shell5c | unsupported: geometric nonlinearity in a Dynamic step is not implemented | 0 |
| shell5d | unsupported: geometric nonlinearity in a Dynamic step is not implemented | 0 |
| shell6 | pass | 0 |
| shell6rot2 | pass | 0 |
| shell7 | fail | 11 |
| shell7rot | fail | 22 |
| shell7rot2 | fail | 27 |
| shellbeam | fail | 478 |
| shellf | missing reference | 0 |
| shellf2 | missing reference | 0 |
| shellnor | fail | 109 |
| simplebeam | fail | 1 |
| simplebeampipe1 | fail | 320 |
| simplebeampipe2 | pass | 0 |
| simplebeampipe3 | missing reference | 0 |
| simplebeampipe4 | pass | 0 |
| simplebeampipe5 | fail | 21 |
| slant | fail | 56 |
| small_pressure_gradient | pass | 0 |
| solidshell1 | pass | 0 |
| solidshell2 | fail | 535 |
| spring1 | pass | 0 |
| spring2 | unsupported: nonlinear spring (*SPRING, NONLINEAR) | 0 |
| spring3 | missing reference | 0 |
| spring4 | missing reference | 0 |
| spring5 | missing reference | 0 |
| spring6 | pass | 0 |
| spring7 | pass | 0 |
| square | unsupported: geometric nonlinearity in a Dynamic step is not implemented | 0 |
| submodel_2d3d | fail | 1421 |
| submodel_2d3d_thermal | fail | 436 |
| submodelbeamp | fail | 50 |
| submodelbeampdouble | error: ccx-rs exited with exit status: 1: ccx-rs: error: failed to read global mesh 'beampdouble.frd.ref': cannot read FRD file 'beampdouble.frd.ref': stream did not contain valid UTF-8: stream did not contain valid UTF-8 | 0 |
| submodeltwobeam | fail | 313 |
| submodeltwobeamnlgeom | fail | 628 |
| submodeltwobeamtemp | fail | 40 |
| substructure | fail | 1 |
| substructure2 | fail | 1 |
| swing | error: ccx-rs exited with exit status: 1: ccx-rs: warning: 1-D/2-D expansion failed (node 1: section thickness is not positive); using the equivalent-element path ccx-rs: error: solution failed: unsupported nonlinear model for element 1: element type B32 has no total-Lagrangian formulation in the nonlinear driver (supported: C3D*, CPS*, CPE*, CAX*; point elements are linear) | 0 |
| tempdiscon | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: heat transfer failed: singular heat-transfer matrix: zero pivot 0.000e0 at node 8; check that every free node is connected to an element and that at least one temperature is prescribed: singular heat-transfer matrix: zero pivot 0.000e0 at node 8; check that every free node is connected to an element and that at least one temperature is prescribed | 0 |
| tensor_elastic_full | fail | 110 |
| tensor_elastic_rotated | fail | 110 |
| tensor_ro_dry | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: unsupported nonlinear model for element 1: material 'RO': material 'RO' has no *ELASTIC definition | 0 |
| tensor_ro_rotated | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: unsupported nonlinear model for element 1: material 'RO': material 'RO' has no *ELASTIC definition | 0 |
| testmortar | fail | 8 |
| thermomech | unsupported: procedure CoupledTemperatureDisplacement is not implemented | 0 |
| thermomech2 | fail | 1 |
| thread | error: ccx-rs exceeded the per-case timeout of 1200 s | 0 |
| transition | error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: invalid *SENSITIVITY: no previous *STATIC step with results | 0 |
| truss | pass | 0 |
| truss2 | fail | 1210 |
| unet1 | pass | 0 |
| unetp1 | pass | 0 |
| uprofile | fail | 2419 |
| userbeam | pass | 0 |
| userbeam2 | pass | 0 |
| userbeam3 | missing reference | 0 |
| vortex1 | pass | 0 |
| vortex2 | pass | 0 |
| vortex3 | pass | 0 |
| wire | unsupported: element type B32 is not supported by the heat-transfer driver | 0 |
| zerocoeff | fail | 12 |
| zerovel | fail | 2 |

## Details

### achtel2

fail
- block `size`, line 0: ours = 1.74e2, reference = 2.56e2, relative error = 32.031250 %

### achtel29

fail
- block `size`, line 0: ours = 1.74e2, reference = 2.56e2, relative error = 32.031250 %

### achtel9

fail
- block `size`, line 0: ours = 1.74e2, reference = 2.56e2, relative error = 32.031250 %

### achtelcas

fail
- block `size`, line 0: ours = 1.74e2, reference = 1.82e2, relative error = 4.395604 %

### acou3

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: singular system: zero or negative pivot at reduced dof 0

### acou4

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: element error: invalid elastic/expansion data for material 'EL': invalid elastic tensor: the stiffness tensor is zero or non-finite

### acou5

fail
- block `STRESS`, line 398: ours = 0e0, reference = -2.87047e5, relative error = 100.000000 %
- block `STRESS`, line 398: ours = 0e0, reference = -2.87047e5, relative error = 100.000000 %
- block `STRESS`, line 398: ours = 0e0, reference = -2.87047e5, relative error = 100.000000 %

### acouquad

error: ccx-rs exceeded the per-case timeout of 1200 s

### anipla

fail
- block `size`, line 0: ours = 6.63e2, reference = 6.57e2, relative error = 0.913242 %

### anipla2

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: nonlinear increment 1/18 did not converge in 50 iterations (residual 5.659522418710594e-6)

### anipla3

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: nonlinear increment 1/18 did not converge in 50 iterations (residual 5.6592337944749715e-6)

### anipla4

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: nonlinear increment 1/18 did not converge in 50 iterations (residual 5.659522418710594e-6)

### anipla_nl_st

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: nonlinear increment 1/13 did not converge in 50 iterations (residual 2.27778436420947e-5)

### ax6

fail
- block `size`, line 0: ours = 3.21e2, reference = 3.85e2, relative error = 16.623377 %

### axial

fail
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 30: ours = 2.104659e-1, reference = -2.188925e-1, relative error = 1.011710 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 31: ours = 2.104659e-1, reference = -2.188925e-1, relative error = 1.011710 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 32: ours = 5.340225e-2, reference = -5.698757e-2, relative error = 0.260115 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 33: ours = 5.340225e-2, reference = -5.698757e-2, relative error = 0.260115 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 38: ours = 7.182456e-2, reference = -6.762146e-2, relative error = 0.328581 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 39: ours = 7.182456e-2, reference = -6.762146e-2, relative error = 0.328581 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 40: ours = 1.21051e-1, reference = -1.18018e-1, relative error = 0.563325 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 41: ours = 1.21051e-1, reference = -1.18018e-1, relative error = 0.563325 %

### axrad

fail
- block `heat flux (elem, integ.pnt.,qx,qy,qz) for set EALL and time 0.7588672E+01`, line 11: ours = -2.708983e2, reference = -2.737858e2, relative error = 0.114873 %
- block `heat flux (elem, integ.pnt.,qx,qy,qz) for set EALL and time 0.7588672E+01`, line 12: ours = -2.708043e2, reference = -2.738635e2, relative error = 0.121704 %
- block `heat flux (elem, integ.pnt.,qx,qy,qz) for set EALL and time 0.7588672E+01`, line 17: ours = 1.268939e3, reference = 1.271645e3, relative error = 0.107652 %
- block `heat flux (elem, integ.pnt.,qx,qy,qz) for set EALL and time 0.7588672E+01`, line 18: ours = 1.268827e3, reference = 1.272136e3, relative error = 0.131641 %
- block `heat flux (elem, integ.pnt.,qx,qy,qz) for set EALL and time 0.7588672E+01`, line 20: ours = -2.709231e2, reference = -2.738109e2, relative error = 0.114885 %
- block `heat flux (elem, integ.pnt.,qx,qy,qz) for set EALL and time 0.7588672E+01`, line 21: ours = -2.708291e2, reference = -2.738885e2, relative error = 0.121712 %
- block `heat flux (elem, integ.pnt.,qx,qy,qz) for set EALL and time 0.7588672E+01`, line 26: ours = 1.269055e3, reference = 1.271761e3, relative error = 0.107652 %
- block `heat flux (elem, integ.pnt.,qx,qy,qz) for set EALL and time 0.7588672E+01`, line 27: ours = 1.268943e3, reference = 1.272253e3, relative error = 0.131681 %
- block `heat flux (elem, integ.pnt.,qx,qy,qz) for set EALL and time 0.7588672E+01`, line 29: ours = -2.708983e2, reference = -2.737858e2, relative error = 0.114873 %
- block `heat flux (elem, integ.pnt.,qx,qy,qz) for set EALL and time 0.7588672E+01`, line 30: ours = -2.708043e2, reference = -2.738635e2, relative error = 0.121704 %
- block `heat flux (elem, integ.pnt.,qx,qy,qz) for set EALL and time 0.7588672E+01`, line 35: ours = 1.268939e3, reference = 1.271645e3, relative error = 0.107652 %
- block `heat flux (elem, integ.pnt.,qx,qy,qz) for set EALL and time 0.7588672E+01`, line 36: ours = 1.268827e3, reference = 1.272136e3, relative error = 0.131641 %
- block `heat flux (elem, integ.pnt.,qx,qy,qz) for set EALL and time 0.7588672E+01`, line 37: ours = -2.708558e2, reference = -2.741181e2, relative error = 0.129783 %
- block `heat flux (elem, integ.pnt.,qx,qy,qz) for set EALL and time 0.7588672E+01`, line 38: ours = -2.711552e2, reference = -2.750253e2, relative error = 0.153963 %
- block `heat flux (elem, integ.pnt.,qx,qy,qz) for set EALL and time 0.7588672E+01`, line 39: ours = -2.715103e2, reference = -2.758312e2, relative error = 0.171898 %
- block `heat flux (elem, integ.pnt.,qx,qy,qz) for set EALL and time 0.7588672E+01`, line 43: ours = 1.268896e3, reference = 1.272645e3, relative error = 0.149146 %
- block `heat flux (elem, integ.pnt.,qx,qy,qz) for set EALL and time 0.7588672E+01`, line 44: ours = 1.269213e3, reference = 1.27379e3, relative error = 0.182086 %
- block `heat flux (elem, integ.pnt.,qx,qy,qz) for set EALL and time 0.7588672E+01`, line 45: ours = 1.269474e3, reference = 1.275037e3, relative error = 0.221312 %
- block `heat flux (elem, integ.pnt.,qx,qy,qz) for set EALL and time 0.7588672E+01`, line 46: ours = -2.708805e2, reference = -2.741431e2, relative error = 0.129795 %
- block `heat flux (elem, integ.pnt.,qx,qy,qz) for set EALL and time 0.7588672E+01`, line 47: ours = -2.7118e2, reference = -2.750504e2, relative error = 0.153975 %
- ... 1009 further deviations

### axrad2

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: heat transfer failed: invalid film coefficient for element 18: -1: invalid film coefficient for element 18: -1

### b31

fail
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 10: ours = 0e0, reference = -6.276549e0, relative error = 0.297122 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 10: ours = 0e0, reference = -3.622989e0, relative error = 0.171506 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 10: ours = 2.106174e3, reference = 2.099897e3, relative error = 0.297143 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 10: ours = 0e0, reference = 4.184366e0, relative error = 0.198081 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 11: ours = 0e0, reference = 6.276549e0, relative error = 0.297122 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 11: ours = 0e0, reference = 2.566757e1, relative error = 1.215062 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 11: ours = 2.106174e3, reference = 2.11245e3, relative error = 0.297096 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 11: ours = 0e0, reference = -4.184366e0, relative error = 0.198081 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 12: ours = 0e0, reference = -6.276549e0, relative error = 0.297122 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 12: ours = 0e0, reference = -3.622989e0, relative error = 0.171506 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 12: ours = 2.106174e3, reference = 2.099897e3, relative error = 0.297143 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 12: ours = 0e0, reference = -4.184366e0, relative error = 0.198081 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 13: ours = 0e0, reference = 6.276549e0, relative error = 0.297122 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 13: ours = 0e0, reference = 2.566757e1, relative error = 1.215062 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 13: ours = 2.106174e3, reference = 2.11245e3, relative error = 0.297096 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 13: ours = 0e0, reference = 4.184366e0, relative error = 0.198081 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 14: ours = 0e0, reference = 6.276549e0, relative error = 0.297122 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 14: ours = 0e0, reference = 3.622989e0, relative error = 0.171506 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 14: ours = -2.106174e3, reference = -2.099897e3, relative error = 0.297143 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 14: ours = 0e0, reference = 4.184366e0, relative error = 0.198081 %
- ... 468 further deviations

### b31nodthi

fail
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 10: ours = 0e0, reference = -6.276551e0, relative error = 0.297122 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 10: ours = 0e0, reference = -3.62299e0, relative error = 0.171507 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 10: ours = 2.106174e3, reference = 2.099897e3, relative error = 0.297143 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 10: ours = 0e0, reference = 4.184367e0, relative error = 0.198081 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 11: ours = 0e0, reference = 6.276551e0, relative error = 0.297122 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 11: ours = 0e0, reference = 2.566758e1, relative error = 1.215062 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 11: ours = 2.106174e3, reference = 2.11245e3, relative error = 0.297096 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 11: ours = 0e0, reference = -4.184367e0, relative error = 0.198081 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 12: ours = 0e0, reference = -6.276551e0, relative error = 0.297122 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 12: ours = 0e0, reference = -3.62299e0, relative error = 0.171507 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 12: ours = 2.106174e3, reference = 2.099897e3, relative error = 0.297143 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 12: ours = 0e0, reference = -4.184367e0, relative error = 0.198081 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 13: ours = 0e0, reference = 6.276551e0, relative error = 0.297122 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 13: ours = 0e0, reference = 2.566758e1, relative error = 1.215062 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 13: ours = 2.106174e3, reference = 2.11245e3, relative error = 0.297096 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 13: ours = 0e0, reference = 4.184367e0, relative error = 0.198081 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 14: ours = 0e0, reference = 6.276551e0, relative error = 0.297122 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 14: ours = 0e0, reference = 3.62299e0, relative error = 0.171507 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 14: ours = -2.106174e3, reference = -2.099897e3, relative error = 0.297143 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 14: ours = 0e0, reference = 4.184367e0, relative error = 0.198081 %
- ... 276 further deviations

### beam10psmooth

fail
- block `DISP`, line 193: ours = 9.52381e-4, reference = 9.47271e-4, relative error = 0.134138 %
- block `DISP`, line 196: ours = 9.52381e-4, reference = 1.02415e-3, relative error = 1.883938 %
- block `DISP`, line 197: ours = 9.52381e-4, reference = 9.85713e-4, relative error = 0.874966 %
- block `DISP`, line 198: ours = 4.7619e-4, reference = 5.12077e-4, relative error = 0.942035 %
- block `DISP`, line 199: ours = 1.90476e-3, reference = 1.91867e-3, relative error = 0.365138 %
- block `DISP`, line 200: ours = 1.42857e-3, reference = 1.43297e-3, relative error = 0.115500 %
- block `DISP`, line 201: ours = 1.42857e-3, reference = 1.47141e-3, relative error = 1.124551 %
- block `DISP`, line 202: ours = 1.90476e-3, reference = 1.95259e-3, relative error = 1.255539 %
- block `DISP`, line 203: ours = 1.90476e-3, reference = 1.93563e-3, relative error = 0.810338 %
- block `DISP`, line 204: ours = 1.42857e-3, reference = 1.48837e-3, relative error = 1.569752 %
- block `DISP`, line 206: ours = 2.38095e-3, reference = 2.38791e-3, relative error = 0.182700 %
- block `DISP`, line 207: ours = 2.38095e-3, reference = 2.40487e-3, relative error = 0.627901 %
- block `DISP`, line 210: ours = 2.38095e-3, reference = 2.40487e-3, relative error = 0.627901 %
- block `DISP`, line 214: ours = 9.52381e-4, reference = 9.47347e-4, relative error = 0.132143 %
- block `DISP`, line 217: ours = 9.52381e-4, reference = 9.8575e-4, relative error = 0.875937 %
- block `DISP`, line 218: ours = 1.90476e-3, reference = 1.91873e-3, relative error = 0.366713 %
- block `DISP`, line 219: ours = 1.42857e-3, reference = 1.47144e-3, relative error = 1.125339 %
- block `DISP`, line 220: ours = 1.42857e-3, reference = 1.43304e-3, relative error = 0.117338 %
- block `DISP`, line 221: ours = 1.90476e-3, reference = 1.93566e-3, relative error = 0.811126 %
- block `DISP`, line 223: ours = 2.38095e-3, reference = 2.40487e-3, relative error = 0.627901 %
- ... 22 further deviations

### beam20t

fail
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 43: ours = 3.149693e-3, reference = 3.105802e-3, relative error = 0.179271 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 44: ours = 4.606076e-3, reference = 4.542058e-3, relative error = 0.261479 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 45: ours = 6.078087e-3, reference = 5.998251e-3, relative error = 0.326087 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 46: ours = 8.848486e-3, reference = 8.75199e-3, relative error = 0.394134 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 47: ours = 1.341847e-2, reference = 1.329256e-2, relative error = 0.514274 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 48: ours = 7.442557e-3, reference = 7.373177e-3, relative error = 0.283380 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 50: ours = -7.442557e-3, reference = -7.373177e-3, relative error = 0.283380 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 51: ours = -1.341847e-2, reference = -1.329256e-2, relative error = 0.514274 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 52: ours = -8.848486e-3, reference = -8.75199e-3, relative error = 0.394134 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 53: ours = -6.078087e-3, reference = -5.998251e-3, relative error = 0.326087 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 54: ours = -4.606076e-3, reference = -4.542058e-3, relative error = 0.261479 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 55: ours = -3.149693e-3, reference = -3.105802e-3, relative error = 0.179271 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 58: ours = -3.149693e-3, reference = -3.105802e-3, relative error = 0.179271 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 59: ours = -4.606076e-3, reference = -4.542058e-3, relative error = 0.261479 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 60: ours = -6.078087e-3, reference = -5.998251e-3, relative error = 0.326087 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 61: ours = -8.848486e-3, reference = -8.75199e-3, relative error = 0.394134 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 62: ours = -1.341847e-2, reference = -1.329256e-2, relative error = 0.514274 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 63: ours = -7.442557e-3, reference = -7.373177e-3, relative error = 0.283380 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 65: ours = 7.442557e-3, reference = 7.373177e-3, relative error = 0.283380 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 66: ours = 1.341847e-2, reference = 1.329256e-2, relative error = 0.514274 %
- ... 4157 further deviations

### beam8f

missing reference

### beam_sens_freq_coord1

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: invalid *SENSITIVITY: no previous *STATIC step with results

### beam_sens_freq_coord2

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: element error: *DESIGN RESPONSE EIGENFREQUENCY needs a preceding *FREQUENCY step; its sensitivity is not implemented yet

### beam_sens_freq_coord3

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: element error: *DESIGN RESPONSE EIGENFREQUENCY needs a preceding *FREQUENCY step; its sensitivity is not implemented yet

### beam_sens_ps13

fail
- block `PS1STRESS 0.1295559E+01 0.4926743E-03 PS1STRESS_RESP`, line 12: ours = 1.327741e0, reference = 1.295559e0, relative error = 2.251557 %
- block `PS3STRESS 0.1295559E+01 0.4926741E-03 PS3STRESS_RESP`, line 13: ours = 4.481351e-1, reference = 1.295559e0, relative error = 59.288523 %
- block `NORM`, line 767: ours = -7.07107e-1, reference = -1e0, relative error = 29.289300 %
- block `NORM`, line 768: ours = -7.07107e-1, reference = -1e0, relative error = 29.289300 %
- block `NORM`, line 769: ours = -7.07107e-1, reference = -1e0, relative error = 29.289300 %
- block `NORM`, line 770: ours = -7.07107e-1, reference = -1e0, relative error = 29.289300 %
- block `NORM`, line 771: ours = -7.07107e-1, reference = -1e0, relative error = 29.289300 %
- block `NORM`, line 772: ours = -7.07107e-1, reference = -1e0, relative error = 29.289300 %
- block `NORM`, line 773: ours = -7.07107e-1, reference = -1e0, relative error = 29.289300 %
- block `NORM`, line 774: ours = -7.07107e-1, reference = -1e0, relative error = 29.289300 %
- block `NORM`, line 775: ours = -7.07107e-1, reference = -1e0, relative error = 29.289300 %
- block `NORM`, line 776: ours = -7.07107e-1, reference = -1e0, relative error = 29.289300 %
- block `NORM`, line 777: ours = -7.07107e-1, reference = -1e0, relative error = 29.289300 %
- block `NORM`, line 778: ours = -7.07107e-1, reference = -1e0, relative error = 29.289300 %
- block `NORM`, line 779: ours = -7.07107e-1, reference = -1e0, relative error = 29.289300 %
- block `NORM`, line 780: ours = -7.07107e-1, reference = -1e0, relative error = 29.289300 %
- block `NORM`, line 781: ours = -7.07107e-1, reference = -1e0, relative error = 29.289300 %
- block `NORM`, line 782: ours = -7.07107e-1, reference = -1e0, relative error = 29.289300 %
- block `NORM`, line 783: ours = -7.07107e-1, reference = -1e0, relative error = 29.289300 %
- block `NORM`, line 784: ours = -7.07107e-1, reference = -1e0, relative error = 29.289300 %
- ... 202 further deviations

### beam_sens_stress_coord1

fail
- block `size`, line 0: ours = 9.64e2, reference = 6.04e2, relative error = 59.602649 %

### beam_sens_stress_coord1_explicit

fail
- block `size`, line 0: ours = 9.64e2, reference = 6.04e2, relative error = 59.602649 %

### beam_sens_stress_coord1_implicit

fail
- block `size`, line 0: ours = 9.64e2, reference = 6.04e2, relative error = 59.602649 %

### beam_sens_stress_coord2

fail
- block `size`, line 0: ours = 9.64e2, reference = 6.04e2, relative error = 59.602649 %

### beamcom

fail
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 20: ours = 1.062274e1, reference = 1.064363e1, relative error = 0.124622 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 20: ours = -2.489493e0, reference = -2.469768e0, relative error = 0.117672 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 23: ours = 1.367579e1, reference = 1.369737e1, relative error = 0.128738 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 23: ours = -1.181041e0, reference = -1.161285e0, relative error = 0.117857 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 26: ours = 1.672885e1, reference = 1.675121e1, relative error = 0.133391 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 26: ours = 1.274113e-1, reference = 1.471842e-1, relative error = 0.117958 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 29: ours = 1.062274e1, reference = 1.064363e1, relative error = 0.124622 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 29: ours = -2.489493e0, reference = -2.469768e0, relative error = 0.117672 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 32: ours = 1.367579e1, reference = 1.369737e1, relative error = 0.128738 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 32: ours = -1.181041e0, reference = -1.161285e0, relative error = 0.117857 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 35: ours = 1.672885e1, reference = 1.675121e1, relative error = 0.133391 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 35: ours = 1.274113e-1, reference = 1.471842e-1, relative error = 0.117958 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 38: ours = 1.062274e1, reference = 1.064363e1, relative error = 0.124622 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 38: ours = -2.489493e0, reference = -2.469768e0, relative error = 0.117672 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 41: ours = 1.367579e1, reference = 1.369737e1, relative error = 0.128738 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 41: ours = -1.181041e0, reference = -1.161285e0, relative error = 0.117857 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 44: ours = 1.672885e1, reference = 1.675121e1, relative error = 0.133391 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 44: ours = 1.274113e-1, reference = 1.471842e-1, relative error = 0.117958 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 45: ours = 1.048079e1, reference = 1.051287e1, relative error = 0.191377 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 45: ours = -2.544581e0, reference = -2.525849e0, relative error = 0.111748 %
- ... 142 further deviations

### beamcontact

fail
- block `size`, line 0: ours = 4.3e2, reference = 6.81e2, relative error = 36.857562 %

### beamcr

fail
- block `size`, line 0: ours = 2.355e3, reference = 7.88e2, relative error = 198.857868 %

### beamcr3

fail
- block `DISP`, line 48: ours = 5.81089e-3, reference = 8.00056e-2, relative error = 23.182442 %
- block `DISP`, line 49: ours = 2.90545e-3, reference = 4.00028e-2, relative error = 11.591219 %
- block `DISP`, line 50: ours = -2.90545e-3, reference = -4.00028e-2, relative error = 11.591219 %
- block `DISP`, line 51: ours = -5.81089e-3, reference = -8.00056e-2, relative error = 23.182442 %
- block `DISP`, line 52: ours = 1.16338e-2, reference = 1.60024e-1, relative error = 46.365128 %
- block `DISP`, line 53: ours = 2.32676e-2, reference = 3.20047e-1, relative error = 92.729943 %
- block `DISP`, line 54: ours = 5.81089e-3, reference = 8.00056e-2, relative error = 23.182442 %
- block `DISP`, line 54: ours = -2.90545e-3, reference = -4.00028e-2, relative error = 11.591219 %
- block `DISP`, line 55: ours = 5.81089e-3, reference = 8.00056e-2, relative error = 23.182442 %
- block `DISP`, line 55: ours = -5.81089e-3, reference = -8.00056e-2, relative error = 23.182442 %
- block `DISP`, line 56: ours = 2.90545e-3, reference = 4.00028e-2, relative error = 11.591219 %
- block `DISP`, line 56: ours = -5.81089e-3, reference = -8.00056e-2, relative error = 23.182442 %
- block `DISP`, line 57: ours = 5.81089e-3, reference = 8.00056e-2, relative error = 23.182442 %
- block `DISP`, line 57: ours = 1.16338e-2, reference = 1.60024e-1, relative error = 46.365128 %
- block `DISP`, line 58: ours = 5.81089e-3, reference = 8.00056e-2, relative error = 23.182442 %
- block `DISP`, line 58: ours = 2.32676e-2, reference = 3.20047e-1, relative error = 92.729943 %
- block `DISP`, line 59: ours = 2.90545e-3, reference = 4.00028e-2, relative error = 11.591219 %
- block `DISP`, line 59: ours = 2.32676e-2, reference = 3.20047e-1, relative error = 92.729943 %
- block `DISP`, line 60: ours = -5.81089e-3, reference = -8.00056e-2, relative error = 23.182442 %
- block `DISP`, line 60: ours = 1.16338e-2, reference = 1.60024e-1, relative error = 46.365128 %
- ... 56 further deviations

### beamdelay

fail
- block `displacements (vx,vy,vz) for set NALL and time 0.1500000E+01`, line 14: ours = 2.194792e-1, reference = 1.31649e-1, relative error = 66.715433 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1500000E+01`, line 14: ours = 1.683355e-2, reference = 1.096999e-2, relative error = 4.453934 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1500000E+01`, line 15: ours = 2.194792e-1, reference = 1.31649e-1, relative error = 66.715433 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1500000E+01`, line 15: ours = 1.683355e-2, reference = 1.096999e-2, relative error = 4.453934 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1500000E+01`, line 16: ours = 2.186355e-1, reference = 1.31345e-1, relative error = 66.305479 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1500000E+01`, line 16: ours = -2.403289e-2, reference = -1.356381e-2, relative error = 7.952267 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1500000E+01`, line 17: ours = 2.186355e-1, reference = 1.31345e-1, relative error = 66.305479 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1500000E+01`, line 17: ours = -2.403289e-2, reference = -1.356381e-2, relative error = 7.952267 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1500000E+01`, line 30: ours = 2.192616e-1, reference = 1.31519e-1, relative error = 66.648892 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1500000E+01`, line 30: ours = 1.681557e-2, reference = 1.095883e-2, relative error = 4.448754 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1500000E+01`, line 31: ours = 2.192396e-1, reference = 1.315066e-1, relative error = 66.641600 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1500000E+01`, line 31: ours = 1.677267e-2, reference = 1.093308e-2, relative error = 4.435727 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1500000E+01`, line 32: ours = 2.192616e-1, reference = 1.31519e-1, relative error = 66.648892 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1500000E+01`, line 32: ours = 1.681557e-2, reference = 1.095883e-2, relative error = 4.448754 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1500000E+01`, line 33: ours = 2.190975e-1, reference = 1.314713e-1, relative error = 66.560475 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1500000E+01`, line 33: ours = 6.549606e-3, reference = 4.796227e-3, relative error = 1.331859 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1500000E+01`, line 34: ours = 2.187774e-1, reference = 1.31329e-1, relative error = 66.425419 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1500000E+01`, line 34: ours = -3.596643e-3, reference = -1.29582e-3, relative error = 1.747695 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1500000E+01`, line 35: ours = 2.186818e-1, reference = 1.313215e-1, relative error = 66.358499 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1500000E+01`, line 35: ours = -1.37501e-2, reference = -7.390465e-3, relative error = 4.830751 %
- ... 1548 further deviations

### beamdy1

missing reference

### beamdy10

missing reference

### beamdy10bm

missing reference

### beamdy10dd

missing reference

### beamdy11

missing reference

### beamdy12

missing reference

### beamdy13

missing reference

### beamdy14

missing reference

### beamdy15

missing reference

### beamdy16

missing reference

### beamdy17

missing reference

### beamdy18

missing reference

### beamdy19

missing reference

### beamdy2

missing reference

### beamdy20

fail
- block `REAL PART IMAGINARY PART`, line 20: ours = 4.869245e12, reference = 4.887708e12, relative error = 0.377744 %
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 64: ours = 9.317961e-1, reference = 9.374014e-1, relative error = 0.561852 %
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 64: ours = 9.023212e-1, reference = 9.087642e-1, relative error = 0.645820 %
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 64: ours = 9.115652e-1, reference = 9.256237e-1, relative error = 1.409167 %
- block `MODE NO FREQUENCY FACTOR`, line 84: ours = 3.511971e5, reference = 3.518623e5, relative error = 0.189051 %
- block `MODE NO FREQUENCY FACTOR`, line 100: ours = 3.511971e5, reference = 3.518623e5, relative error = 0.189051 %
- block `size`, line 0: ours = 3.114e3, reference = 2e3, relative error = 55.700000 %

### beamdy3

missing reference

### beamdy4

missing reference

### beamdy5

missing reference

### beamdy6

missing reference

### beamdy7

missing reference

### beamdy7bm

missing reference

### beamdy8

missing reference

### beamdy9

missing reference

### beamdynamic

fail
- block `size`, line 0: ours = 6.124e3, reference = 9.62e3, relative error = 36.340956 %

### beamdynamic2

missing reference

### beamexpdy1

fail
- block `displacements (vx,vy,vz) for set N1 and time 0.1000000E-04`, line 10: ours = -3.875694e-2, reference = -1.462209e-2, relative error = 165.057458 %
- block `ENER`, line 378: ours = 7.78315e-4, reference = 5.67978e-4, relative error = 37.032596 %

### beamf

fail
- block `REAL PART IMAGINARY PART`, line 20: ours = 4.869245e12, reference = 4.887708e12, relative error = 0.377744 %
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 64: ours = 9.317961e-1, reference = 9.374014e-1, relative error = 0.561852 %
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 64: ours = 9.023212e-1, reference = 9.087642e-1, relative error = 0.645820 %
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 64: ours = 9.115652e-1, reference = 9.256237e-1, relative error = 1.409167 %
- block `DISP`, line 390: ours = -6.50935e3, reference = 6.50937e3, relative error = 199.992319 %
- block `DISP`, line 390: ours = -5.55961e2, reference = 5.55963e2, relative error = 17.081269 %
- block `DISP`, line 391: ours = -6.50935e3, reference = 6.50937e3, relative error = 199.992319 %
- block `DISP`, line 391: ours = 5.55961e2, reference = -5.55963e2, relative error = 17.081269 %
- block `DISP`, line 392: ours = -6.50935e3, reference = 6.50937e3, relative error = 199.992319 %
- block `DISP`, line 392: ours = 5.55961e2, reference = -5.55963e2, relative error = 17.081269 %
- block `DISP`, line 393: ours = -6.50935e3, reference = 6.50937e3, relative error = 199.992319 %
- block `DISP`, line 393: ours = -5.55961e2, reference = 5.55963e2, relative error = 17.081269 %
- block `DISP`, line 406: ours = -6.50935e3, reference = 6.50936e3, relative error = 199.992165 %
- block `DISP`, line 406: ours = -2.77951e2, reference = 2.77952e2, relative error = 8.539728 %
- block `DISP`, line 407: ours = -6.5093e3, reference = 6.50931e3, relative error = 199.990629 %
- block `DISP`, line 408: ours = -6.50935e3, reference = 6.50936e3, relative error = 199.992165 %
- block `DISP`, line 408: ours = 2.77951e2, reference = -2.77952e2, relative error = 8.539728 %
- block `DISP`, line 409: ours = -6.50947e3, reference = 6.50948e3, relative error = 199.995852 %
- block `DISP`, line 409: ours = 5.56056e2, reference = -5.56058e2, relative error = 17.084188 %
- block `DISP`, line 410: ours = -6.50958e3, reference = 6.50959e3, relative error = 199.999232 %
- ... 4876 further deviations

### beamf2

missing reference

### beamf3

fail
- block `REAL PART IMAGINARY PART`, line 13: ours = 2.330596e11, reference = 2.210906e11, relative error = 0.244927 %
- block `REAL PART IMAGINARY PART`, line 14: ours = 2.984957e11, reference = 3.089593e11, relative error = 0.214122 %
- block `REAL PART IMAGINARY PART`, line 16: ours = 1.048872e12, reference = 1.092663e12, relative error = 0.896116 %
- block `REAL PART IMAGINARY PART`, line 18: ours = 2.587845e12, reference = 2.693672e12, relative error = 2.165589 %
- block `REAL PART IMAGINARY PART`, line 19: ours = 2.69108e12, reference = 2.734897e12, relative error = 0.896648 %
- block `REAL PART IMAGINARY PART`, line 20: ours = 4.869245e12, reference = 4.886754e12, relative error = 0.358295 %
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 64: ours = 9.317961e-1, reference = 9.373993e-1, relative error = 0.561668 %
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 64: ours = 9.023212e-1, reference = 9.101069e-1, relative error = 0.780443 %
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 64: ours = 8.289121e-1, reference = 8.335191e-1, relative error = 0.461808 %
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 64: ours = 9.945371e-1, reference = 9.89447e-1, relative error = 0.510235 %
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 64: ours = 9.115652e-1, reference = 9.256653e-1, relative error = 1.413402 %
- block `DISP`, line 659: ours = -6.50935e3, reference = 6.78412e3, relative error = 195.949806 %
- block `DISP`, line 659: ours = -5.55961e2, reference = 5.70636e2, relative error = 16.606384 %
- block `DISP`, line 660: ours = -6.50935e3, reference = 6.78412e3, relative error = 195.949806 %
- block `DISP`, line 660: ours = 5.55961e2, reference = -5.70636e2, relative error = 16.606384 %
- block `DISP`, line 661: ours = -6.50935e3, reference = 6.32603e3, relative error = 189.197420 %
- block `DISP`, line 661: ours = 5.55961e2, reference = -5.71437e2, relative error = 16.618191 %
- block `DISP`, line 662: ours = -6.50935e3, reference = 6.32603e3, relative error = 189.197420 %
- block `DISP`, line 662: ours = -5.55961e2, reference = 5.71437e2, relative error = 16.618191 %
- block `DISP`, line 675: ours = -6.50935e3, reference = 6.78377e3, relative error = 195.944647 %
- ... 6559 further deviations

### beamf3submodel

fail
- block `DISP`, line 199: ours = 4.27872e-3, reference = 2.74287e-3, relative error = 0.332351 %
- block `DISP`, line 199: ours = 4.32831e-2, reference = 4.62916e-2, relative error = 0.651026 %
- block `DISP`, line 201: ours = -3.59559e-4, reference = -2.74287e-3, relative error = 0.515738 %
- block `DISP`, line 201: ours = 4.73689e-2, reference = 3.75252e-2, relative error = 2.130132 %
- block `DISP`, line 201: ours = 2.74604e-2, reference = 4.62916e-2, relative error = 4.074985 %
- block `DISP`, line 203: ours = 3.29295e-3, reference = 2.77935e-3, relative error = 0.111141 %
- block `DISP`, line 203: ours = 8.41723e-2, reference = 8.75027e-2, relative error = 0.720683 %
- block `DISP`, line 205: ours = 2.0206e-5, reference = -2.77935e-3, relative error = 0.605811 %
- block `DISP`, line 205: ours = 1.39583e-1, reference = 1.3104e-1, relative error = 1.848666 %
- block `DISP`, line 205: ours = 7.21058e-2, reference = 8.75027e-2, relative error = 3.331819 %
- block `DISP`, line 207: ours = 1.19391e-1, reference = 1.22285e-1, relative error = 0.626248 %
- block `DISP`, line 209: ours = 4.38795e-6, reference = -2.36271e-3, relative error = 0.512229 %
- block `DISP`, line 209: ours = 2.81958e-1, reference = 2.75419e-1, relative error = 1.415010 %
- block `DISP`, line 209: ours = 1.09422e-1, reference = 1.22285e-1, relative error = 2.783494 %
- block `DISP`, line 211: ours = 1.48498e-1, reference = 1.50873e-1, relative error = 0.513939 %
- block `DISP`, line 213: ours = -1.30384e-5, reference = -1.90382e-3, relative error = 0.409156 %
- block `DISP`, line 213: ours = 4.6735e-1, reference = 4.61828e-1, relative error = 1.194935 %
- block `DISP`, line 213: ours = 1.40432e-1, reference = 1.50873e-1, relative error = 2.259385 %
- block `DISP`, line 214: ours = -4.2781e-3, reference = -2.76193e-3, relative error = 0.328092 %
- block `DISP`, line 214: ours = 3.62869e-2, reference = 3.23771e-2, relative error = 0.846063 %
- ... 233 further deviations

### beamf4

fail
- block `size`, line 0: ours = 6.5e1, reference = 3e0, relative error = 2066.666667 %
- block `size`, line 0: ours = 3.114e3, reference = 3e0, relative error = 103700.000000 %

### beamfsh1

missing reference

### beamfsms

fail
- block `REAL PART IMAGINARY PART`, line 13: ours = 2.330596e11, reference = 9.876191e10, relative error = 6.646361 %
- block `REAL PART IMAGINARY PART`, line 14: ours = 2.984957e11, reference = 1.679485e11, relative error = 6.460750 %
- block `REAL PART IMAGINARY PART`, line 15: ours = 4.432121e11, reference = 3.097424e11, relative error = 6.605383 %
- block `REAL PART IMAGINARY PART`, line 16: ours = 1.048872e12, reference = 8.393554e11, relative error = 10.368926 %
- block `REAL PART IMAGINARY PART`, line 17: ours = 1.540528e12, reference = 8.446284e11, relative error = 34.439905 %
- block `REAL PART IMAGINARY PART`, line 18: ours = 2.587845e12, reference = 1.020834e12, relative error = 77.550999 %
- block `REAL PART IMAGINARY PART`, line 19: ours = 2.69108e12, reference = 1.396331e12, relative error = 64.076818 %
- block `REAL PART IMAGINARY PART`, line 20: ours = 4.869245e12, reference = 2.02062e12, relative error = 140.977769 %
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 57: ours = 9.126e-8, reference = 1.003575e-7, relative error = 0.419731 %
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 57: ours = 9.126e-8, reference = 1.003575e-7, relative error = 0.419731 %
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 57: ours = 9.126e-8, reference = 1.003575e-7, relative error = 0.419731 %
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 57: ours = 2.065245e-6, reference = 2.167459e-6, relative error = 4.715845 %
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 57: ours = 2.02722e-6, reference = 2.107306e-6, relative error = 3.694926 %
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 57: ours = 9.8865e-8, reference = 1.563979e-7, relative error = 2.654394 %
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 64: ours = 9.317961e-1, reference = 8.454083e-1, relative error = 8.676509 %
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 64: ours = 9.023212e-1, reference = 8.065915e-1, relative error = 9.614779 %
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 64: ours = 8.289121e-1, reference = 7.676089e-1, relative error = 6.157094 %
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 64: ours = 9.945371e-1, reference = 9.911986e-1, relative error = 0.335308 %
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 64: ours = 9.976486e-1, reference = 9.956516e-1, relative error = 0.200572 %
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 64: ours = 9.115652e-1, reference = 8.697929e-1, relative error = 4.195474 %
- ... 5440 further deviations

### beamfstrucdamp

missing reference

### beamfsubmodel

fail
- block `DISP`, line 199: ours = -3.13812e3, reference = -3.39104e3, relative error = 3.807872 %
- block `DISP`, line 199: ours = 4.76966e2, reference = 1.13775e3, relative error = 9.948525 %
- block `DISP`, line 199: ours = -1.94291e2, reference = 3.68136e1, relative error = 3.479427 %
- block `DISP`, line 201: ours = -2.00745e3, reference = -3.39104e3, relative error = 20.830830 %
- block `DISP`, line 201: ours = -3.65388e2, reference = -1.13775e3, relative error = 11.628403 %
- block `DISP`, line 201: ours = -1.36992e2, reference = -3.68136e1, relative error = 1.508250 %
- block `DISP`, line 203: ours = -5.89424e3, reference = -6.09048e3, relative error = 2.954518 %
- block `DISP`, line 203: ours = 1.65125e3, reference = 2.01691e3, relative error = 5.505245 %
- block `DISP`, line 203: ours = -2.0473e2, reference = -4.58481e1, relative error = 2.392068 %
- block `DISP`, line 205: ours = -5.16474e3, reference = -6.09048e3, relative error = 13.937606 %
- block `DISP`, line 205: ours = -1.4459e3, reference = -2.01691e3, relative error = 8.596920 %
- block `DISP`, line 205: ours = -1.51218e1, reference = 4.58481e1, relative error = 0.917941 %
- block `DISP`, line 207: ours = -6.60197e3, reference = -6.63051e3, relative error = 0.429688 %
- block `DISP`, line 207: ours = 2.20487e3, reference = 2.19522e3, relative error = 0.145287 %
- block `DISP`, line 207: ours = -5.44795e1, reference = 1.45417e1, relative error = 1.039158 %
- block `DISP`, line 209: ours = -6.58164e3, reference = -6.63051e3, relative error = 0.735769 %
- block `DISP`, line 209: ours = -2.11498e3, reference = -2.19522e3, relative error = 1.208064 %
- block `DISP`, line 209: ours = 6.53201e1, reference = -1.45417e1, relative error = 1.202370 %
- block `DISP`, line 211: ours = -5.0636e3, reference = -4.90252e3, relative error = 2.425162 %
- block `DISP`, line 211: ours = 2.01463e3, reference = 1.622e3, relative error = 5.911295 %
- ... 88 further deviations

### beamfsuper

fail
- block `REAL PART IMAGINARY PART`, line 20: ours = 4.869309e12, reference = 4.887708e12, relative error = 0.376434 %
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 64: ours = 9.323791e-1, reference = 9.374014e-1, relative error = 0.503415 %
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 64: ours = 9.022657e-1, reference = 9.087642e-1, relative error = 0.651383 %
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 64: ours = 9.116375e-1, reference = 9.256237e-1, relative error = 1.401920 %
- block `size`, line 0: ours = 3.067e3, reference = 3.113e3, relative error = 1.477674 %

### beamhf

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: unsupported nonlinear model for element 1: material 'HY': material 'HY' has no *ELASTIC definition

### beamhtbf

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: invalid load: element 28: body heat flux (*DFLUX,BF) is not supported by the heat driver

### beamhtbo

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: heat transfer failed: singular heat-transfer matrix: zero pivot 0.000e0 at node 261; check that every free node is connected to an element and that at least one temperature is prescribed: singular heat-transfer matrix: zero pivot 0.000e0 at node 261; check that every free node is connected to an element and that at least one temperature is prescribed

### beamhtcr

fail
- block `size`, line 0: ours = 1.803e3, reference = 3.603e3, relative error = 49.958368 %

### beamhtcr2

fail
- block `size`, line 0: ours = 3.603e3, reference = 1.803e3, relative error = 99.833611 %

### beamhtfc

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: singular system: zero or negative pivot at reduced dof 0

### beamhtfc2

error: restart writer 'beamhtfc.inp' exited with exit status: 1: ccx-rs: error: solution failed: singular system: zero or negative pivot at reduced dof 0

### beamhtfcaero

fail
- block `size`, line 0: ours = 2.83e2, reference = 5.39e2, relative error = 47.495362 %

### beamhtfcaerothne

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: singular system: zero or negative pivot at reduced dof 0

### beamhtfcnu

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: singular system: zero or negative pivot at reduced dof 0

### beamimpdy1

fail
- block `ENER`, line 378: ours = 3.21847e-3, reference = 2.80868e-3, relative error = 14.590128 %

### beamimpdy1nodirect

fail
- block `ENER`, line 378: ours = 1.98389e-3, reference = 2.53449e-3, relative error = 21.724292 %

### beamimpdy2

fail
- block `displacements (vx,vy,vz) for set N1 and time 0.1000000E-03`, line 10: ours = -2.349816e-2, reference = -2.394725e-2, relative error = 1.875330 %
- block `ENER`, line 378: ours = -3.47105e-1, reference = 2.09668e-4, relative error = 165649.821623 %

### beammix

fail
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 11: ours = 2.076039e-5, reference = 2.086724e-5, relative error = 0.512047 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 12: ours = 1.049456e-5, reference = 1.056285e-5, relative error = 0.327259 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = -6.415867e-8, reference = -3.811436e-8, relative error = 0.124810 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = 1.004742e-5, reference = 1.007663e-5, relative error = 0.139980 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 18: ours = -6.451563e-1, reference = -5.27176e-1, relative error = 6.890206 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 18: ours = -2.839791e-1, reference = 8.767061e-3, relative error = 17.096763 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 18: ours = -2.813197e-1, reference = -1.609771e-1, relative error = 7.028167 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 18: ours = 8.23357e-2, reference = 7.436044e-2, relative error = 0.465766 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 18: ours = 9.491216e-1, reference = 9.734373e-1, relative error = 1.420069 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 18: ours = 4.032024e-3, reference = -5.322813e-2, relative error = 3.344069 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 19: ours = 3.634219e-2, reference = 1.264488e-2, relative error = 1.383954 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 19: ours = 7.810396e-3, reference = -5.114323e-2, relative error = 3.442970 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 19: ours = -4.11849e-3, reference = -3.076167e-2, relative error = 1.555997 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 19: ours = 4.595405e-2, reference = 5.349506e-2, relative error = 0.440405 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 19: ours = -2.895552e-1, reference = -2.98e-1, relative error = 0.493187 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 19: ours = 6.797482e-3, reference = 1.775947e-2, relative error = 0.640195 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 20: ours = 7.423414e-1, reference = 7.288928e-1, relative error = 0.785416 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 20: ours = 3.11974e-1, reference = 2.510595e-1, relative error = 3.557487 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 20: ours = 3.423776e-1, reference = 3.257464e-1, relative error = 0.971284 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 20: ours = 8.24632e-2, reference = 8.021394e-2, relative error = 0.131360 %
- ... 250 further deviations

### beammpc

fail
- block `displacements (vx,vy,vz) for set N1 and time 0.1000000E+01`, line 10: ours = 2.019517e-3, reference = 2.068908e-3, relative error = 0.124781 %
- block `displacements (vx,vy,vz) for set N1 and time 0.1000000E+01`, line 11: ours = 3.819909e-2, reference = 3.95822e-2, relative error = 3.494273 %

### beammr

fail
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = 0e0, reference = 3.01264e-1, relative error = 100.000000 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = 0e0, reference = -1.773417e-1, relative error = 58.865878 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = 0e0, reference = -1.249427e-3, relative error = 0.414728 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 15: ours = 0e0, reference = 1.773395e-1, relative error = 58.865148 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 15: ours = 0e0, reference = 3.012617e-1, relative error = 99.999237 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 15: ours = 0e0, reference = -1.248417e-3, relative error = 0.414393 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 16: ours = 0e0, reference = -3.01264e-1, relative error = 100.000000 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 16: ours = 0e0, reference = 1.773417e-1, relative error = 58.865878 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 16: ours = 0e0, reference = -1.249427e-3, relative error = 0.414728 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 17: ours = 0e0, reference = -1.773395e-1, relative error = 58.865148 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 17: ours = 0e0, reference = -3.012617e-1, relative error = 99.999237 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 17: ours = 0e0, reference = -1.248417e-3, relative error = 0.414393 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 30: ours = 0e0, reference = 2.484092e-1, relative error = 82.455654 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 30: ours = 0e0, reference = -5.838991e-2, relative error = 19.381642 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 30: ours = 0e0, reference = -7.1285e-3, relative error = 2.366197 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 31: ours = 0e0, reference = 2.094405e-1, relative error = 69.520587 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 31: ours = 0e0, reference = 4.532911e-2, relative error = 15.046308 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 31: ours = 0e0, reference = -1.527914e-3, relative error = 0.507168 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 32: ours = 0e0, reference = 1.953034e-1, relative error = 64.827991 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 32: ours = 0e0, reference = 1.637104e-1, relative error = 54.341176 %
- ... 3918 further deviations

### beammrco

fail
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = 0e0, reference = 3.012444e-1, relative error = 99.988018 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = 0e0, reference = -1.773113e-1, relative error = 58.852564 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = 0e0, reference = -1.231067e-3, relative error = 0.408612 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 15: ours = 0e0, reference = 1.77363e-1, relative error = 58.869724 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 15: ours = 0e0, reference = 3.012744e-1, relative error = 99.997975 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 15: ours = 0e0, reference = -1.263124e-3, relative error = 0.419252 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 16: ours = 0e0, reference = -3.01256e-1, relative error = 99.991868 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 16: ours = 0e0, reference = 1.773044e-1, relative error = 58.850274 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 16: ours = 0e0, reference = -1.229222e-3, relative error = 0.407999 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 17: ours = 0e0, reference = -1.773741e-1, relative error = 58.873409 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 17: ours = 0e0, reference = -3.012805e-1, relative error = 100.000000 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 17: ours = 0e0, reference = -1.264448e-3, relative error = 0.419691 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 30: ours = 0e0, reference = 2.483994e-1, relative error = 82.447885 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 30: ours = 0e0, reference = -5.838225e-2, relative error = 19.378038 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 30: ours = 0e0, reference = -7.121164e-3, relative error = 2.363633 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 31: ours = 0e0, reference = 2.094361e-1, relative error = 69.515319 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 31: ours = 0e0, reference = 4.53239e-2, relative error = 15.043755 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 31: ours = 0e0, reference = -1.529042e-3, relative error = 0.507514 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 32: ours = 0e0, reference = 1.953135e-1, relative error = 64.827793 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 32: ours = 0e0, reference = 1.637102e-1, relative error = 54.338133 %
- ... 3920 further deviations

### beammrlin

fail
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = 0e0, reference = 2.5e-1, relative error = 100.000000 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = 0e0, reference = -2.5e-1, relative error = 100.000000 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 15: ours = 0e0, reference = 2.5e-1, relative error = 100.000000 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 15: ours = 0e0, reference = 2.5e-1, relative error = 100.000000 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 16: ours = 0e0, reference = -2.5e-1, relative error = 100.000000 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 16: ours = 0e0, reference = 2.5e-1, relative error = 100.000000 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 17: ours = 0e0, reference = -2.5e-1, relative error = 100.000000 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 17: ours = 0e0, reference = -2.5e-1, relative error = 100.000000 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 30: ours = 0e0, reference = 2.302944e-1, relative error = 92.117760 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 30: ours = 0e0, reference = -1.153494e-1, relative error = 46.139760 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 30: ours = 0e0, reference = -5.637465e-3, relative error = 2.254986 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 31: ours = 0e0, reference = 2.15958e-1, relative error = 86.383200 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 32: ours = 0e0, reference = 2.302944e-1, relative error = 92.117760 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 32: ours = 0e0, reference = 1.153494e-1, relative error = 46.139760 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 32: ours = 0e0, reference = 5.637465e-3, relative error = 2.254986 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 33: ours = 0e0, reference = 1.153494e-1, relative error = 46.139760 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 33: ours = 0e0, reference = 2.302944e-1, relative error = 92.117760 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 33: ours = 0e0, reference = -5.637465e-3, relative error = 2.254986 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 34: ours = 0e0, reference = 2.15958e-1, relative error = 86.383200 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 35: ours = 0e0, reference = -1.153494e-1, relative error = 46.139760 %
- ... 3101 further deviations

### beamnh

fail
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 11: ours = -8.675717e-2, reference = -7.423281e-2, relative error = 0.884840 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 12: ours = -8.675717e-2, reference = -7.423281e-2, relative error = 0.884840 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 12: ours = -8.675717e-2, reference = -7.423281e-2, relative error = 0.884840 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 13: ours = -8.675717e-2, reference = -7.423281e-2, relative error = 0.884840 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = 1.69186e0, reference = 1.415438e0, relative error = 19.529079 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 15: ours = -8.675717e-2, reference = -7.423281e-2, relative error = 0.884840 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 15: ours = 1.69186e0, reference = 1.415438e0, relative error = 19.529079 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 16: ours = -8.675717e-2, reference = -7.423281e-2, relative error = 0.884840 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 16: ours = -8.675717e-2, reference = -7.423281e-2, relative error = 0.884840 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 16: ours = 1.69186e0, reference = 1.415438e0, relative error = 19.529079 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 17: ours = -8.675717e-2, reference = -7.423281e-2, relative error = 0.884840 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 17: ours = 1.69186e0, reference = 1.415438e0, relative error = 19.529079 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 18: ours = -2.168929e-2, reference = -1.85582e-2, relative error = 0.221210 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 19: ours = -4.337859e-2, reference = -3.71164e-2, relative error = 0.442421 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 20: ours = -6.506788e-2, reference = -5.567461e-2, relative error = 0.663630 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 21: ours = -8.675717e-2, reference = -7.423281e-2, relative error = 0.884840 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 21: ours = -2.168929e-2, reference = -1.85582e-2, relative error = 0.221210 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 22: ours = -8.675717e-2, reference = -7.423281e-2, relative error = 0.884840 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 22: ours = -4.337859e-2, reference = -3.71164e-2, relative error = 0.442421 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 23: ours = -8.675717e-2, reference = -7.423281e-2, relative error = 0.884840 %
- ... 902 further deviations

### beamnlptp

fail
- block `size`, line 0: ours = 5.29e2, reference = 2.107e3, relative error = 74.893213 %

### beamnlt

fail
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 520: ours = -5.835988e2, reference = -5.842992e2, relative error = 0.118619 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 521: ours = -5.897532e2, reference = -5.904609e2, relative error = 0.119856 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 528: ours = -5.897532e2, reference = -5.904609e2, relative error = 0.119856 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 529: ours = -5.835988e2, reference = -5.842992e2, relative error = 0.118619 %

### beamog

fail
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = 8.464315e-1, reference = 8.54949e-1, relative error = 0.996258 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 15: ours = 8.464315e-1, reference = 8.54949e-1, relative error = 0.996258 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 16: ours = 8.464315e-1, reference = 8.54949e-1, relative error = 0.996258 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 17: ours = 8.464315e-1, reference = 8.54949e-1, relative error = 0.996258 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 30: ours = 8.464314e-1, reference = 8.54949e-1, relative error = 0.996270 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 31: ours = 8.464315e-1, reference = 8.54949e-1, relative error = 0.996258 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 32: ours = 8.464314e-1, reference = 8.54949e-1, relative error = 0.996270 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 33: ours = 8.464314e-1, reference = 8.54949e-1, relative error = 0.996270 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 34: ours = 8.464315e-1, reference = 8.54949e-1, relative error = 0.996258 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 35: ours = 8.464314e-1, reference = 8.54949e-1, relative error = 0.996270 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 36: ours = 8.464314e-1, reference = 8.54949e-1, relative error = 0.996270 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 37: ours = 8.464315e-1, reference = 8.54949e-1, relative error = 0.996258 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 38: ours = 8.464314e-1, reference = 8.54949e-1, relative error = 0.996270 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 39: ours = 8.464314e-1, reference = 8.54949e-1, relative error = 0.996270 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 40: ours = 8.464315e-1, reference = 8.54949e-1, relative error = 0.996258 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 41: ours = 8.464314e-1, reference = 8.54949e-1, relative error = 0.996270 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 43: ours = 1.058039e-1, reference = 1.068686e-1, relative error = 0.124534 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 44: ours = 1.587059e-1, reference = 1.603029e-1, relative error = 0.186795 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 45: ours = 2.116079e-1, reference = 2.137372e-1, relative error = 0.249056 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 46: ours = 2.645098e-1, reference = 2.671716e-1, relative error = 0.311340 %
- ... 467 further deviations

### beamp2rotate

fail
- block `DISP`, line 381: ours = 4.89728e-1, reference = 5.0007e-1, relative error = 0.121664 %
- block `DISP`, line 382: ours = 4.89728e-1, reference = 5.0007e-1, relative error = 0.121664 %
- block `DISP`, line 383: ours = -4.89658e-1, reference = -4.9993e-1, relative error = 0.120840 %
- block `DISP`, line 384: ours = -4.89658e-1, reference = -4.9993e-1, relative error = 0.120840 %
- block `DISP`, line 385: ours = 5.13764e-2, reference = 3.91774e-5, relative error = 0.603934 %
- block `DISP`, line 385: ours = 7.53214e0, reference = 8.50047e0, relative error = 11.391488 %
- block `DISP`, line 386: ours = -5.13764e-2, reference = -3.91774e-5, relative error = 0.603934 %
- block `DISP`, line 386: ours = 7.53214e0, reference = 8.50047e0, relative error = 11.391488 %
- block `DISP`, line 387: ours = -4.0005e-1, reference = -3.91774e-5, relative error = 4.705749 %
- block `DISP`, line 387: ours = 5.78739e0, reference = 7.50047e0, relative error = 20.152768 %
- block `DISP`, line 387: ours = -7.27381e0, reference = -8.49996e0, relative error = 14.424497 %
- block `DISP`, line 388: ours = 4.0005e-1, reference = 3.91774e-5, relative error = 4.705749 %
- block `DISP`, line 388: ours = 5.78739e0, reference = 7.50047e0, relative error = 20.152768 %
- block `DISP`, line 388: ours = -7.27381e0, reference = -8.49996e0, relative error = 14.424497 %
- block `DISP`, line 389: ours = 4.89799e-1, reference = 5.0007e-1, relative error = 0.120829 %
- block `DISP`, line 390: ours = 4.89861e-1, reference = 5.00071e-1, relative error = 0.120111 %
- block `DISP`, line 391: ours = 4.89799e-1, reference = 5.0007e-1, relative error = 0.120829 %
- block `DISP`, line 395: ours = -4.89621e-1, reference = -4.9993e-1, relative error = 0.121276 %
- block `DISP`, line 396: ours = -4.89626e-1, reference = -4.99929e-1, relative error = 0.121205 %
- block `DISP`, line 397: ours = -4.89621e-1, reference = -4.9993e-1, relative error = 0.121276 %
- ... 1824 further deviations

### beamp3

fail
- block `total surface force (fx,fy,fz) and moment about the origin(mx,my,mz)`, line 14: ours = 0e0, reference = 8.99964e0, relative error = 12.499974 %
- block `total surface force (fx,fy,fz) and moment about the origin(mx,my,mz)`, line 14: ours = 0e0, reference = -7.199727e1, relative error = 100.000000 %
- block `total surface force (fx,fy,fz) and moment about the origin(mx,my,mz)`, line 14: ours = 0e0, reference = 4.49982e0, relative error = 6.249987 %
- block `moment about the center of gravity(mx,my,mz)`, line 22: ours = 0e0, reference = -1.799943e1, relative error = 100.000000 %
- block `area, normal force (+ = tension), shear force (size), torque and bending moment (size)`, line 26: ours = 0e0, reference = 8.99964e0, relative error = 49.999583 %
- block `area, normal force (+ = tension), shear force (size), torque and bending moment (size)`, line 26: ours = 0e0, reference = 1.799943e1, relative error = 100.000000 %
- block `total surface force (fx,fy,fz) and moment about the origin(mx,my,mz)`, line 34: ours = 0e0, reference = -8.99964e0, relative error = 12.499974 %
- block `total surface force (fx,fy,fz) and moment about the origin(mx,my,mz)`, line 34: ours = 0e0, reference = 7.199727e1, relative error = 100.000000 %
- block `total surface force (fx,fy,fz) and moment about the origin(mx,my,mz)`, line 34: ours = 0e0, reference = -4.49982e0, relative error = 6.249987 %
- block `moment about the center of gravity(mx,my,mz)`, line 42: ours = 0e0, reference = 1.799943e1, relative error = 100.000000 %
- block `area, normal force (+ = tension), shear force (size), torque and bending moment (size)`, line 46: ours = 0e0, reference = 8.99964e0, relative error = 49.999583 %
- block `area, normal force (+ = tension), shear force (size), torque and bending moment (size)`, line 46: ours = 0e0, reference = 1.799943e1, relative error = 100.000000 %
- block `size`, line 0: ours = 6.46e2, reference = 6.44e2, relative error = 0.310559 %

### beamp_huge_expansion

fail
- block `DISP`, line 925: ours = 1.07729e-1, reference = 1.18325e-1, relative error = 1.309764 %
- block `DISP`, line 926: ours = 1.07729e-1, reference = 1.18325e-1, relative error = 1.309764 %
- block `DISP`, line 927: ours = 1.07563e-1, reference = 1.18124e-1, relative error = 1.305437 %
- block `DISP`, line 927: ours = 7.90112e-1, reference = 7.89045e-1, relative error = 0.131891 %
- block `DISP`, line 928: ours = 1.07563e-1, reference = 1.18124e-1, relative error = 1.305437 %
- block `DISP`, line 928: ours = 7.90112e-1, reference = 7.89045e-1, relative error = 0.131891 %
- block `DISP`, line 941: ours = 1.07653e-1, reference = 1.18255e-1, relative error = 1.310505 %
- block `DISP`, line 942: ours = 1.07641e-1, reference = 1.18243e-1, relative error = 1.310505 %
- block `DISP`, line 943: ours = 1.07653e-1, reference = 1.18255e-1, relative error = 1.310505 %
- block `DISP`, line 944: ours = 1.07625e-1, reference = 1.18217e-1, relative error = 1.309269 %
- block `DISP`, line 945: ours = 1.07541e-1, reference = 1.18127e-1, relative error = 1.308527 %
- block `DISP`, line 946: ours = 1.07543e-1, reference = 1.18118e-1, relative error = 1.307168 %
- block `DISP`, line 947: ours = 1.07488e-1, reference = 1.18055e-1, relative error = 1.306179 %
- block `DISP`, line 947: ours = 7.9012e-1, reference = 7.89053e-1, relative error = 0.131891 %
- block `DISP`, line 948: ours = 1.07477e-1, reference = 1.18044e-1, relative error = 1.306179 %
- block `DISP`, line 948: ours = 7.9013e-1, reference = 7.89063e-1, relative error = 0.131891 %
- block `DISP`, line 949: ours = 1.07488e-1, reference = 1.18055e-1, relative error = 1.306179 %
- block `DISP`, line 949: ours = 7.9012e-1, reference = 7.89053e-1, relative error = 0.131891 %
- block `DISP`, line 950: ours = 1.07543e-1, reference = 1.18118e-1, relative error = 1.307168 %
- block `DISP`, line 951: ours = 1.07541e-1, reference = 1.18127e-1, relative error = 1.308527 %
- ... 255 further deviations

### beampd

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: element error: nonlinear iteration failed: non-finite value in the line-search trial state

### beamperror

fail
- block `ERROR`, line 412: ours = 4.61284e1, reference = 4.73663e1, relative error = 2.546899 %
- block `ERROR`, line 414: ours = 4.60474e1, reference = 4.61093e1, relative error = 0.127355 %
- block `ERROR`, line 420: ours = 4.59865e1, reference = 4.61734e1, relative error = 0.384535 %
- block `ERROR`, line 424: ours = 4.25869e1, reference = 4.44053e1, relative error = 3.741240 %
- block `ERROR`, line 425: ours = 4.25869e1, reference = 4.44053e1, relative error = 3.741240 %
- block `ERROR`, line 429: ours = 4.59865e1, reference = 4.61734e1, relative error = 0.384535 %
- block `ERROR`, line 435: ours = 4.60474e1, reference = 4.61093e1, relative error = 0.127355 %
- block `ERROR`, line 437: ours = 4.61284e1, reference = 4.73663e1, relative error = 2.546899 %
- block `ERROR`, line 442: ours = 4.61284e1, reference = 4.73663e1, relative error = 2.546899 %
- block `ERROR`, line 444: ours = 4.60474e1, reference = 4.61093e1, relative error = 0.127355 %
- block `ERROR`, line 450: ours = 4.59865e1, reference = 4.61734e1, relative error = 0.384535 %
- block `ERROR`, line 454: ours = 4.25869e1, reference = 4.44053e1, relative error = 3.741240 %
- block `ERROR`, line 457: ours = 4.61284e1, reference = 4.73663e1, relative error = 2.546899 %
- block `ERROR`, line 459: ours = 4.60474e1, reference = 4.61093e1, relative error = 0.127355 %
- block `ERROR`, line 465: ours = 4.59865e1, reference = 4.61734e1, relative error = 0.384535 %
- block `ERROR`, line 469: ours = 4.25869e1, reference = 4.44053e1, relative error = 3.741240 %
- block `ERROR`, line 484: ours = 4.61284e1, reference = 4.73663e1, relative error = 2.546899 %
- block `ERROR`, line 488: ours = 4.60474e1, reference = 4.61093e1, relative error = 0.127355 %
- block `ERROR`, line 500: ours = 4.59865e1, reference = 4.61734e1, relative error = 0.384535 %
- block `ERROR`, line 508: ours = 4.25869e1, reference = 4.44053e1, relative error = 3.741240 %
- ... 16 further deviations

### beampic

fail
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = -4.087404e-5, reference = -1.862073e-4, relative error = 0.165736 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 15: ours = 4.087404e-5, reference = -1.044809e-4, relative error = 0.165761 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 16: ours = -4.087404e-5, reference = -1.834236e-4, relative error = 0.162562 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 17: ours = 4.087404e-5, reference = -1.016479e-4, relative error = 0.162530 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 30: ours = -1.867493e-5, reference = -1.639725e-4, relative error = 0.165696 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 31: ours = 2.200231e-14, reference = -1.452544e-4, relative error = 0.165647 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 32: ours = 1.867493e-5, reference = -1.266351e-4, relative error = 0.165710 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 33: ours = 1.058203e-7, reference = -1.444868e-4, relative error = 0.164892 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 34: ours = 1.737227e-14, reference = -1.438738e-4, relative error = 0.164072 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 35: ours = -1.058203e-7, reference = -1.433053e-4, relative error = 0.163303 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 36: ours = -1.867493e-5, reference = -1.61169e-4, relative error = 0.162499 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 37: ours = 1.287475e-14, reference = -1.424418e-4, relative error = 0.162439 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 38: ours = 1.867493e-5, reference = -1.238086e-4, relative error = 0.162487 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 39: ours = 1.058203e-7, reference = -1.430923e-4, relative error = 0.163302 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 40: ours = 1.739668e-14, reference = -1.438977e-4, relative error = 0.164099 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 41: ours = -1.058203e-7, reference = -1.44682e-4, relative error = 0.164873 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 53: ours = -7.642178e-5, reference = -1.719304e-4, relative error = 0.108917 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 54: ours = -5.959481e-5, reference = -1.674467e-4, relative error = 0.122993 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 55: ours = -4.886196e-5, reference = -1.692314e-4, relative error = 0.137268 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 56: ours = -3.801963e-6, reference = -1.366057e-4, relative error = 0.151448 %
- ... 109 further deviations

### beampik

fail
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 11: ours = -1.319886e-2, reference = -6.86551e-3, relative error = 5.022327 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 12: ours = -1.319886e-2, reference = -6.86551e-3, relative error = 5.022327 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 12: ours = -1.319886e-2, reference = -6.86551e-3, relative error = 5.022327 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 13: ours = -1.319886e-2, reference = -6.86551e-3, relative error = 5.022327 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = 2.309436e-1, reference = 1.261039e-1, relative error = 83.137556 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 15: ours = -1.319887e-2, reference = -6.86551e-3, relative error = 5.022335 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 15: ours = 2.309436e-1, reference = 1.261039e-1, relative error = 83.137556 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 16: ours = -1.319887e-2, reference = -6.86551e-3, relative error = 5.022335 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 16: ours = -1.319887e-2, reference = -6.86551e-3, relative error = 5.022335 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 16: ours = 2.309436e-1, reference = 1.261039e-1, relative error = 83.137556 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 17: ours = -1.319887e-2, reference = -6.86551e-3, relative error = 5.022335 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 17: ours = 2.309436e-1, reference = 1.261039e-1, relative error = 83.137556 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 18: ours = -3.299716e-3, reference = -1.716377e-3, relative error = 1.255583 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 19: ours = -6.599432e-3, reference = -3.432755e-3, relative error = 2.511165 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 20: ours = -9.899148e-3, reference = -5.149132e-3, relative error = 3.766748 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 21: ours = -1.319886e-2, reference = -6.86551e-3, relative error = 5.022327 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 21: ours = -3.299716e-3, reference = -1.716377e-3, relative error = 1.255583 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 22: ours = -1.319886e-2, reference = -6.86551e-3, relative error = 5.022327 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 22: ours = -6.599432e-3, reference = -3.432755e-3, relative error = 2.511165 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 23: ours = -1.319886e-2, reference = -6.86551e-3, relative error = 5.022327 %
- ... 1740 further deviations

### beampiso

fail
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = 2.275399e-1, reference = 2.279841e-1, relative error = 0.194838 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 15: ours = 2.275399e-1, reference = 2.279841e-1, relative error = 0.194838 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 16: ours = 2.275399e-1, reference = 2.279841e-1, relative error = 0.194838 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 17: ours = 2.275399e-1, reference = 2.279841e-1, relative error = 0.194838 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 30: ours = 2.275399e-1, reference = 2.279841e-1, relative error = 0.194838 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 31: ours = 2.275399e-1, reference = 2.279841e-1, relative error = 0.194838 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 32: ours = 2.275399e-1, reference = 2.279841e-1, relative error = 0.194838 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 33: ours = 2.275399e-1, reference = 2.279841e-1, relative error = 0.194838 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 34: ours = 2.275399e-1, reference = 2.279841e-1, relative error = 0.194838 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 35: ours = 2.275399e-1, reference = 2.279841e-1, relative error = 0.194838 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 36: ours = 2.275399e-1, reference = 2.279841e-1, relative error = 0.194838 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 37: ours = 2.275399e-1, reference = 2.279841e-1, relative error = 0.194838 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 38: ours = 2.275399e-1, reference = 2.279841e-1, relative error = 0.194838 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 39: ours = 2.275399e-1, reference = 2.279841e-1, relative error = 0.194838 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 40: ours = 2.275399e-1, reference = 2.279841e-1, relative error = 0.194838 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 41: ours = 2.275399e-1, reference = 2.279841e-1, relative error = 0.194838 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 50: ours = 1.279912e-1, reference = 1.28241e-1, relative error = 0.109569 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 51: ours = 1.422124e-1, reference = 1.4249e-1, relative error = 0.121763 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 52: ours = 1.564337e-1, reference = 1.56739e-1, relative error = 0.133913 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 53: ours = 1.706549e-1, reference = 1.70988e-1, relative error = 0.146107 %
- ... 271 further deviations

### beampiso2

error: ccx-rs exceeded the per-case timeout of 1200 s

### beampkin

fail
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = 2.309436e-1, reference = 2.278213e-1, relative error = 1.370504 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 15: ours = 2.309436e-1, reference = 2.278213e-1, relative error = 1.370504 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 16: ours = 2.309436e-1, reference = 2.278213e-1, relative error = 1.370504 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 17: ours = 2.309436e-1, reference = 2.278213e-1, relative error = 1.370504 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 30: ours = 2.309436e-1, reference = 2.278213e-1, relative error = 1.370504 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 31: ours = 2.309436e-1, reference = 2.278213e-1, relative error = 1.370504 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 32: ours = 2.309436e-1, reference = 2.278213e-1, relative error = 1.370504 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 33: ours = 2.309436e-1, reference = 2.278213e-1, relative error = 1.370504 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 34: ours = 2.309436e-1, reference = 2.278213e-1, relative error = 1.370504 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 35: ours = 2.309436e-1, reference = 2.278213e-1, relative error = 1.370504 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 36: ours = 2.309436e-1, reference = 2.278213e-1, relative error = 1.370504 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 37: ours = 2.309436e-1, reference = 2.278213e-1, relative error = 1.370504 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 38: ours = 2.309436e-1, reference = 2.278213e-1, relative error = 1.370504 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 39: ours = 2.309436e-1, reference = 2.278213e-1, relative error = 1.370504 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 40: ours = 2.309436e-1, reference = 2.278213e-1, relative error = 1.370504 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 41: ours = 2.309436e-1, reference = 2.278213e-1, relative error = 1.370504 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 43: ours = 2.886796e-2, reference = 2.847766e-2, relative error = 0.171318 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 44: ours = 4.330193e-2, reference = 4.271649e-2, relative error = 0.256973 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 45: ours = 5.773591e-2, reference = 5.695532e-2, relative error = 0.342633 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 46: ours = 7.216989e-2, reference = 7.119415e-2, relative error = 0.428292 %
- ... 442 further deviations

### beampl

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: unsupported nonlinear model for element 1: material 'HY': material 'HY' has no *ELASTIC definition

### beamplane

fail
- block `size`, line 0: ours = 7.88e2, reference = 3.143e3, relative error = 74.928412 %

### beampo3

fail
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 274: ours = 4.357478e1, reference = 3.377245e2, relative error = 87.097537 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 274: ours = 4.682887e1, reference = 4.357478e1, relative error = 0.963534 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 274: ours = 3.377245e2, reference = 4.682887e1, relative error = 86.134003 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 274: ours = -5.322038e0, reference = 2.124518e1, relative error = 7.866536 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 274: ours = 2.124518e1, reference = 1.357635e1, relative error = 2.270735 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 274: ours = 1.357635e1, reference = -5.322038e0, relative error = 5.595800 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 275: ours = 4.213626e1, reference = 3.322899e2, relative error = 85.914300 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 275: ours = 4.513803e1, reference = 4.213626e1, relative error = 0.888822 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 275: ours = 3.322899e2, reference = 4.513803e1, relative error = 85.025478 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 275: ours = 1.540595e0, reference = 4.531381e0, relative error = 0.885570 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 275: ours = 4.531381e0, reference = 2.345438e1, relative error = 5.603087 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 275: ours = 2.345438e1, reference = 1.540595e0, relative error = 6.488657 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 276: ours = -5.264542e-1, reference = 7.729021e1, relative error = 23.041463 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 276: ours = -1.025035e1, reference = -5.264542e-1, relative error = 2.879239 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 276: ours = 7.729021e1, reference = -1.025035e1, relative error = 25.920702 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 276: ours = -5.373145e0, reference = 5.702769e0, relative error = 3.279571 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 276: ours = 5.702769e0, reference = -5.476037e0, relative error = 3.310037 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 277: ours = -8.513972e-1, reference = 7.584331e1, relative error = 22.709252 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 277: ours = -1.05666e1, reference = -8.513972e-1, relative error = 2.876665 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 277: ours = 7.584331e1, reference = -1.05666e1, relative error = 25.585917 %
- ... 1266 further deviations

### beampo4

fail
- block `size`, line 0: ours = 5.29e2, reference = 7.88e2, relative error = 32.868020 %

### beampo5

fail
- block `size`, line 0: ours = 5.29e2, reference = 7.88e2, relative error = 32.868020 %

### beampo6

fail
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = 4.631743e-2, reference = 6.053273e-2, relative error = 23.483659 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = 4.309891e-3, reference = 5.655433e-3, relative error = 2.222834 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 15: ours = 4.631743e-2, reference = 6.053273e-2, relative error = 23.483659 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 15: ours = 4.309891e-3, reference = 5.655433e-3, relative error = 2.222834 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 16: ours = 4.631743e-2, reference = 6.053273e-2, relative error = 23.483659 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 16: ours = -4.309891e-3, reference = -5.655433e-3, relative error = 2.222834 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 17: ours = 4.631743e-2, reference = 6.053273e-2, relative error = 23.483659 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 17: ours = -4.309891e-3, reference = -5.655433e-3, relative error = 2.222834 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 30: ours = 4.625423e-2, reference = 6.047156e-2, relative error = 23.487013 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 30: ours = 4.304294e-3, reference = 5.647422e-3, relative error = 2.218846 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 31: ours = 4.62453e-2, reference = 6.046243e-2, relative error = 23.486682 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 31: ours = 4.292386e-3, reference = 5.634444e-3, relative error = 2.217078 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 32: ours = 4.625423e-2, reference = 6.047156e-2, relative error = 23.487013 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 32: ours = 4.304294e-3, reference = 5.647422e-3, relative error = 2.218846 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 33: ours = 4.626217e-2, reference = 6.047805e-2, relative error = 23.484617 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 33: ours = 2.13562e-3, reference = 2.80844e-3, relative error = 1.111498 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 34: ours = 4.622806e-2, reference = 6.044416e-2, relative error = 23.484981 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 35: ours = 4.626217e-2, reference = 6.047805e-2, relative error = 23.484617 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 35: ours = -2.13562e-3, reference = -2.80844e-3, relative error = 1.111498 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 36: ours = 4.625423e-2, reference = 6.047156e-2, relative error = 23.487013 %
- ... 713 further deviations

### beamprb

fail
- block `DISP`, line 385: ours = 0e0, reference = 1.83899e-3, relative error = 100.000000 %
- block `DISP`, line 385: ours = 0e0, reference = 2.68681e-4, relative error = 14.610248 %
- block `DISP`, line 386: ours = 0e0, reference = 1.83899e-3, relative error = 100.000000 %
- block `DISP`, line 386: ours = 0e0, reference = -2.68681e-4, relative error = 14.610248 %
- block `DISP`, line 387: ours = 0e0, reference = 1.83899e-3, relative error = 100.000000 %
- block `DISP`, line 387: ours = 0e0, reference = -2.68681e-4, relative error = 14.610248 %
- block `DISP`, line 388: ours = 0e0, reference = 1.83899e-3, relative error = 100.000000 %
- block `DISP`, line 388: ours = 0e0, reference = 2.68681e-4, relative error = 14.610248 %
- block `DISP`, line 401: ours = 0e0, reference = 1.82035e-3, relative error = 98.986400 %
- block `DISP`, line 401: ours = 0e0, reference = 6.50478e-6, relative error = 0.353715 %
- block `DISP`, line 401: ours = 0e0, reference = 1.19268e-4, relative error = 6.485517 %
- block `DISP`, line 402: ours = 0e0, reference = 1.80788e-3, relative error = 98.308311 %
- block `DISP`, line 403: ours = 0e0, reference = 1.82035e-3, relative error = 98.986400 %
- block `DISP`, line 403: ours = 0e0, reference = -6.50478e-6, relative error = 0.353715 %
- block `DISP`, line 403: ours = 0e0, reference = -1.19268e-4, relative error = 6.485517 %
- block `DISP`, line 404: ours = 0e0, reference = 1.81697e-3, relative error = 98.802604 %
- block `DISP`, line 404: ours = 0e0, reference = -2.27939e-4, relative error = 12.394793 %
- block `DISP`, line 405: ours = 0e0, reference = 1.80303e-3, relative error = 98.044579 %
- block `DISP`, line 405: ours = 0e0, reference = -2.0574e-4, relative error = 11.187663 %
- block `DISP`, line 406: ours = 0e0, reference = 1.81697e-3, relative error = 98.802604 %
- ... 512 further deviations

### beampsuper

fail
- block `size`, line 0: ours = 6.32e2, reference = 6.41e2, relative error = 1.404056 %

### beampt

fail
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 274: ours = -8.909771e2, reference = -9.070191e2, relative error = 1.768651 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 275: ours = -8.909771e2, reference = -9.070191e2, relative error = 1.768651 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 276: ours = -8.909771e2, reference = -9.070191e2, relative error = 1.768651 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 277: ours = -8.909771e2, reference = -9.070191e2, relative error = 1.768651 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 278: ours = -8.909771e2, reference = -9.070191e2, relative error = 1.768651 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 279: ours = -8.909771e2, reference = -9.070191e2, relative error = 1.768651 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 280: ours = -8.909771e2, reference = -9.070191e2, relative error = 1.768651 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 281: ours = -8.909771e2, reference = -9.070191e2, relative error = 1.768651 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 282: ours = -8.909771e2, reference = -9.070191e2, relative error = 1.768651 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 283: ours = -8.909771e2, reference = -9.070191e2, relative error = 1.768651 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 284: ours = -8.909771e2, reference = -9.070191e2, relative error = 1.768651 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 285: ours = -8.909771e2, reference = -9.070191e2, relative error = 1.768651 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 286: ours = -8.909771e2, reference = -9.070191e2, relative error = 1.768651 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 287: ours = -8.909771e2, reference = -9.070191e2, relative error = 1.768651 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 288: ours = -8.909771e2, reference = -9.070191e2, relative error = 1.768651 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 289: ours = -8.909771e2, reference = -9.070191e2, relative error = 1.768651 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 290: ours = -8.909771e2, reference = -9.070191e2, relative error = 1.768651 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 291: ours = -8.909771e2, reference = -9.070191e2, relative error = 1.768651 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 292: ours = -8.909771e2, reference = -9.070191e2, relative error = 1.768651 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 293: ours = -8.909771e2, reference = -9.070191e2, relative error = 1.768651 %
- ... 236 further deviations

### beamptied7

missing reference

### beamrb

fail
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = 0e0, reference = 9.440114e-2, relative error = 54.098074 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = 0e0, reference = -7.921461e-2, relative error = 45.395192 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = 0e0, reference = -1.966892e-4, relative error = 0.112716 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 15: ours = 0e0, reference = 7.921461e-2, relative error = 45.395192 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 15: ours = 0e0, reference = 9.440114e-2, relative error = 54.098074 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 15: ours = 0e0, reference = -1.966892e-4, relative error = 0.112716 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 16: ours = 0e0, reference = -9.440114e-2, relative error = 54.098074 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 16: ours = 0e0, reference = 7.921461e-2, relative error = 45.395192 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 16: ours = 0e0, reference = -1.966892e-4, relative error = 0.112716 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 17: ours = 0e0, reference = -7.921461e-2, relative error = 45.395192 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 17: ours = 0e0, reference = -9.440114e-2, relative error = 54.098074 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 17: ours = 0e0, reference = -1.966892e-4, relative error = 0.112716 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 30: ours = 0e0, reference = 9.060451e-2, relative error = 51.922355 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 30: ours = 0e0, reference = -3.581067e-2, relative error = 20.521874 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 30: ours = 0e0, reference = -1.966892e-4, relative error = 0.112716 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 31: ours = 0e0, reference = 8.680788e-2, relative error = 49.746636 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 31: ours = 0e0, reference = 7.593265e-3, relative error = 4.351441 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 31: ours = 0e0, reference = -1.966892e-4, relative error = 0.112716 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 32: ours = 0e0, reference = 8.301124e-2, relative error = 47.570911 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 32: ours = 0e0, reference = 5.09972e-2, relative error = 29.224756 %
- ... 2097 further deviations

### beamrb2

fail
- block `forces (fx,fy,fz) for set NALL and time 0.1000000E+01`, line 538: ours = 0e0, reference = 2.699756e3, relative error = 100.000000 %

### beamread

fail
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 14: ours = 1.105828e-15, reference = 1.426537e-4, relative error = 1.884693 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 14: ours = 3.63777e-16, reference = 1.426537e-4, relative error = 1.884693 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 14: ours = 3.301187e-16, reference = 7.569055e-3, relative error = 99.999841 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 15: ours = 1.012964e-15, reference = -1.426537e-4, relative error = 1.884693 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 15: ours = 4.751692e-16, reference = 1.426537e-4, relative error = 1.884693 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 15: ours = -1.229993e-16, reference = 7.569055e-3, relative error = 99.999841 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 16: ours = 9.72121e-16, reference = -1.426537e-4, relative error = 1.884693 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 16: ours = 4.333077e-16, reference = -1.426537e-4, relative error = 1.884693 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 16: ours = -4.818472e-16, reference = 7.569055e-3, relative error = 99.999841 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 17: ours = 1.046043e-15, reference = 1.426537e-4, relative error = 1.884693 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 17: ours = 4.83816e-16, reference = -1.426537e-4, relative error = 1.884693 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 17: ours = -1.079819e-16, reference = 7.569055e-3, relative error = 99.999841 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 30: ours = 1.024863e-15, reference = 7.132701e-5, relative error = 0.942349 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 30: ours = 4.373367e-16, reference = 1.426596e-4, relative error = 1.884771 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 30: ours = 1.624787e-16, reference = 7.569063e-3, relative error = 99.999947 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 31: ours = 3.833958e-16, reference = 1.426658e-4, relative error = 1.884853 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 31: ours = 6.681179e-17, reference = 7.569067e-3, relative error = 100.000000 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 32: ours = 9.336728e-16, reference = -7.132701e-5, relative error = 0.942349 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 32: ours = 4.054887e-16, reference = 1.426596e-4, relative error = 1.884771 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 32: ours = -3.212629e-17, reference = 7.569063e-3, relative error = 99.999947 %
- ... 1180 further deviations

### beamread2

fail
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 14: ours = 1.105828e-15, reference = 1.426537e-4, relative error = 1.884693 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 14: ours = 3.63777e-16, reference = 1.426537e-4, relative error = 1.884693 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 14: ours = 3.301187e-16, reference = 7.569055e-3, relative error = 99.999841 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 15: ours = 1.012964e-15, reference = -1.426537e-4, relative error = 1.884693 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 15: ours = 4.751692e-16, reference = 1.426537e-4, relative error = 1.884693 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 15: ours = -1.229993e-16, reference = 7.569055e-3, relative error = 99.999841 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 16: ours = 9.72121e-16, reference = -1.426537e-4, relative error = 1.884693 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 16: ours = 4.333077e-16, reference = -1.426537e-4, relative error = 1.884693 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 16: ours = -4.818472e-16, reference = 7.569055e-3, relative error = 99.999841 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 17: ours = 1.046043e-15, reference = 1.426537e-4, relative error = 1.884693 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 17: ours = 4.83816e-16, reference = -1.426537e-4, relative error = 1.884693 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 17: ours = -1.079819e-16, reference = 7.569055e-3, relative error = 99.999841 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 30: ours = 1.024863e-15, reference = 7.132701e-5, relative error = 0.942349 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 30: ours = 4.373367e-16, reference = 1.426596e-4, relative error = 1.884771 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 30: ours = 1.624787e-16, reference = 7.569063e-3, relative error = 99.999947 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 31: ours = 3.833958e-16, reference = 1.426658e-4, relative error = 1.884853 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 31: ours = 6.681179e-17, reference = 7.569067e-3, relative error = 100.000000 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 32: ours = 9.336728e-16, reference = -7.132701e-5, relative error = 0.942349 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 32: ours = 4.054887e-16, reference = 1.426596e-4, relative error = 1.884771 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 32: ours = -3.212629e-17, reference = 7.569063e-3, relative error = 99.999947 %
- ... 1180 further deviations

### beamread4

fail
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 14: ours = 1.105828e-15, reference = 1.635393e-4, relative error = 0.639786 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 14: ours = 3.63777e-16, reference = 2.55359e-2, relative error = 99.899537 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 14: ours = 3.301187e-16, reference = 8.672369e-3, relative error = 33.927359 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 15: ours = 1.012964e-15, reference = -1.635393e-4, relative error = 0.639786 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 15: ours = 4.751692e-16, reference = 2.55359e-2, relative error = 99.899537 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 15: ours = -1.229993e-16, reference = 8.672369e-3, relative error = 33.927359 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 16: ours = 9.72121e-16, reference = -5.049939e-5, relative error = 0.197560 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 16: ours = 4.333077e-16, reference = 2.530342e-2, relative error = 98.990047 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 16: ours = -4.818472e-16, reference = 2.580326e-3, relative error = 10.094548 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 17: ours = 1.046043e-15, reference = 5.049939e-5, relative error = 0.197560 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 17: ours = 4.83816e-16, reference = 2.530342e-2, relative error = 98.990047 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 17: ours = -1.079819e-16, reference = 2.580326e-3, relative error = 10.094548 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 30: ours = 1.024863e-15, reference = 8.173286e-5, relative error = 0.319749 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 30: ours = 4.373367e-16, reference = 2.555435e-2, relative error = 99.971715 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 30: ours = 1.624787e-16, reference = 8.66962e-3, relative error = 33.916605 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 31: ours = 3.833958e-16, reference = 2.556158e-2, relative error = 100.000000 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 31: ours = 6.681179e-17, reference = 8.669362e-3, relative error = 33.915595 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 32: ours = 9.336728e-16, reference = -8.173286e-5, relative error = 0.319749 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 32: ours = 4.054887e-16, reference = 2.555435e-2, relative error = 99.971715 %
- block `displacements (vx,vy,vz) for set NALL and time 0.3000000E+01`, line 32: ours = -3.212629e-17, reference = 8.66962e-3, relative error = 33.916605 %
- ... 1561 further deviations

### beamstraight

fail
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 12: ours = 1.039445e-2, reference = 1.255389e-2, relative error = 0.165622 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 13: ours = 1.039445e-2, reference = 1.255389e-2, relative error = 0.165622 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = 1.963121e0, reference = 1.286446e0, relative error = 51.898822 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = -1.064056e-1, reference = -2.495633e-2, relative error = 6.246900 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 15: ours = 1.963121e0, reference = 1.286446e0, relative error = 51.898822 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 15: ours = -1.064056e-1, reference = -2.495633e-2, relative error = 6.246900 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 16: ours = 1.900685e0, reference = 1.275618e0, relative error = 47.940652 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 16: ours = -4.612211e-1, reference = -2.016798e-1, relative error = 19.905993 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 17: ours = 1.900685e0, reference = 1.275618e0, relative error = 47.940652 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 17: ours = -4.612211e-1, reference = -2.016798e-1, relative error = 19.905993 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 25: ours = 1.422223e-2, reference = 1.146271e-2, relative error = 0.211646 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 30: ours = 1.97142e0, reference = 1.294052e0, relative error = 51.951972 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 30: ours = -1.040386e-1, reference = -2.162476e-2, relative error = 6.320880 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 31: ours = 1.982491e0, reference = 1.303835e0, relative error = 52.050758 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 31: ours = -1.020431e-1, reference = -1.861709e-2, relative error = 6.398510 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 32: ours = 1.97142e0, reference = 1.294052e0, relative error = 51.951972 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 32: ours = -1.040386e-1, reference = -2.162476e-2, relative error = 6.320880 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 33: ours = 1.949011e0, reference = 1.284431e0, relative error = 50.971173 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 33: ours = -1.945336e-1, reference = -6.803743e-2, relative error = 9.701854 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 34: ours = 1.93343e0, reference = 1.281316e0, relative error = 50.015071 %
- ... 1816 further deviations

### beamt3

fail
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 274: ours = 3.497738e2, reference = 3.482862e2, relative error = 0.143321 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 277: ours = -4.465623e2, reference = -4.485342e2, relative error = 0.189980 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 278: ours = 8.315263e2, reference = 8.331519e2, relative error = 0.156616 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 280: ours = 1.95615e2, reference = 1.967187e2, relative error = 0.106334 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 283: ours = 3.335435e2, reference = 3.321757e2, relative error = 0.131779 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 284: ours = -4.898019e2, reference = -4.919611e2, relative error = 0.208025 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 287: ours = 8.006473e2, reference = 8.019275e2, relative error = 0.123339 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 290: ours = -3.448061e2, reference = -3.435866e2, relative error = 0.117491 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 291: ours = -4.031218e2, reference = -4.048634e2, relative error = 0.167792 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 292: ours = 3.665911e2, reference = 3.650479e2, relative error = 0.148677 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 294: ours = -4.911664e1, reference = -4.795692e1, relative error = 0.111731 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 294: ours = 1.956556e2, reference = 1.96859e2, relative error = 0.115940 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 295: ours = -8.360424e2, reference = -8.349644e2, relative error = 0.103858 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 296: ours = 1.966676e2, reference = 1.978736e2, relative error = 0.116190 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 296: ours = 1.982621e2, reference = 1.995102e2, relative error = 0.120246 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 296: ours = 8.636277e2, reference = 8.658472e2, relative error = 0.213834 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 296: ours = 9.948992e1, reference = 1.006212e2, relative error = 0.108991 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 296: ours = -9.77474e1, reference = -9.89533e1, relative error = 0.116181 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 297: ours = -3.776074e1, reference = -3.65773e1, relative error = 0.114017 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 298: ours = -4.463998e2, reference = -4.483286e2, relative error = 0.185827 %
- ... 16 further deviations

### beamt4

fail
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 274: ours = -4.05153e0, reference = -4.005939e0, relative error = 0.164525 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 274: ours = -2.113131e1, reference = -2.102409e1, relative error = 0.386927 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 275: ours = -1.276491e1, reference = -1.26956e1, relative error = 0.250120 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 275: ours = 3.95463e0, reference = 4.005849e0, relative error = 0.184835 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 275: ours = -2.135897e1, reference = -2.123085e1, relative error = 0.462349 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 276: ours = -1.264515e1, reference = -1.25932e1, relative error = 0.187473 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 276: ours = 1.701459e1, reference = 1.705512e1, relative error = 0.146261 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 277: ours = 1.340438e1, reference = 1.344251e1, relative error = 0.137600 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 277: ours = 1.255036e1, reference = 1.259279e1, relative error = 0.153118 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 277: ours = 2.727261e1, reference = 2.731455e1, relative error = 0.151350 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 278: ours = -4.051674e0, reference = -4.006082e0, relative error = 0.164529 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 278: ours = -2.113126e1, reference = -2.102404e1, relative error = 0.386927 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 279: ours = -1.276511e1, reference = -1.26958e1, relative error = 0.250120 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 279: ours = 3.954385e0, reference = 4.005609e0, relative error = 0.184853 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 279: ours = -2.135911e1, reference = -2.1231e1, relative error = 0.462313 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 280: ours = -1.264452e1, reference = -1.259259e1, relative error = 0.187401 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 280: ours = 1.701463e1, reference = 1.705515e1, relative error = 0.146225 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 281: ours = 1.340449e1, reference = 1.344262e1, relative error = 0.137600 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 281: ours = 1.255086e1, reference = 1.259328e1, relative error = 0.153082 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 281: ours = 2.727276e1, reference = 2.731469e1, relative error = 0.151314 %
- ... 594 further deviations

### beamth

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: heat transfer failed: singular heat-transfer matrix: zero pivot 0.000e0 at node 261; check that every free node is connected to an element and that at least one temperature is prescribed: singular heat-transfer matrix: zero pivot 0.000e0 at node 261; check that every free node is connected to an element and that at least one temperature is prescribed

### beamtor

fail
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 11: ours = 1.517449e-15, reference = 2.036087e-9, relative error = 0.654858 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 11: ours = -1.007739e-15, reference = 3.962783e-9, relative error = 1.274534 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 12: ours = -6.31872e-8, reference = -7.761839e-8, relative error = 4.641443 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 12: ours = 3.781697e-16, reference = 5.077481e-10, relative error = 0.163305 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 12: ours = -2.566035e-16, reference = 9.882904e-10, relative error = 0.317860 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 13: ours = -3.809352e-7, reference = -3.109203e-7, relative error = 22.518600 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 13: ours = 4.566881e-15, reference = 8.244886e-9, relative error = 2.651767 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 13: ours = -2.831585e-15, reference = 1.555148e-8, relative error = 5.001759 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = -2.008511e-7, reference = -2.329216e-7, relative error = 10.314701 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = 3.032568e-15, reference = 4.613143e-9, relative error = 1.483705 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = -1.958503e-15, reference = 8.855186e-9, relative error = 2.848057 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 18: ours = -6.771714e0, reference = 6.809451e-2, relative error = 11.435290 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 18: ours = -3.992447e0, reference = -3.175522e-2, relative error = 6.621773 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 18: ours = -3.977659e0, reference = 1.423212e-1, relative error = 6.888083 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 18: ours = -4.844931e1, reference = -3.613843e1, relative error = 20.582226 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 18: ours = -4.399687e1, reference = -5.819699e1, relative error = 23.740796 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 18: ours = 1.029191e-1, reference = 1.442151e0, relative error = 2.239025 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 19: ours = -1.931392e1, reference = 5.077351e-2, relative error = 32.375306 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 19: ours = -3.034567e1, reference = -3.520872e-1, relative error = 50.145458 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 19: ours = -3.034207e1, reference = 4.062403e-1, relative error = 51.407266 %
- ... 299 further deviations

### beamuamp

fail
- block `displacements (vx,vy,vz) for set NALL and time 0.5000000E+00`, line 14: ours = 0e0, reference = 2.192611e-2, relative error = 100.000000 %
- block `displacements (vx,vy,vz) for set NALL and time 0.5000000E+00`, line 14: ours = 0e0, reference = 2.009079e-3, relative error = 9.162952 %
- block `displacements (vx,vy,vz) for set NALL and time 0.5000000E+00`, line 15: ours = 0e0, reference = 2.192611e-2, relative error = 100.000000 %
- block `displacements (vx,vy,vz) for set NALL and time 0.5000000E+00`, line 15: ours = 0e0, reference = 2.009079e-3, relative error = 9.162952 %
- block `displacements (vx,vy,vz) for set NALL and time 0.5000000E+00`, line 16: ours = 0e0, reference = 2.191766e-2, relative error = 99.961461 %
- block `displacements (vx,vy,vz) for set NALL and time 0.5000000E+00`, line 16: ours = 0e0, reference = -2.08116e-3, relative error = 9.491697 %
- block `displacements (vx,vy,vz) for set NALL and time 0.5000000E+00`, line 17: ours = 0e0, reference = 2.191766e-2, relative error = 99.961461 %
- block `displacements (vx,vy,vz) for set NALL and time 0.5000000E+00`, line 17: ours = 0e0, reference = -2.08116e-3, relative error = 9.491697 %
- block `displacements (vx,vy,vz) for set NALL and time 0.5000000E+00`, line 30: ours = 0e0, reference = 2.190455e-2, relative error = 99.901670 %
- block `displacements (vx,vy,vz) for set NALL and time 0.5000000E+00`, line 30: ours = 0e0, reference = 2.007144e-3, relative error = 9.154127 %
- block `displacements (vx,vy,vz) for set NALL and time 0.5000000E+00`, line 31: ours = 0e0, reference = 2.190265e-2, relative error = 99.893004 %
- block `displacements (vx,vy,vz) for set NALL and time 0.5000000E+00`, line 31: ours = 0e0, reference = 2.00286e-3, relative error = 9.134589 %
- block `displacements (vx,vy,vz) for set NALL and time 0.5000000E+00`, line 32: ours = 0e0, reference = 2.190455e-2, relative error = 99.901670 %
- block `displacements (vx,vy,vz) for set NALL and time 0.5000000E+00`, line 32: ours = 0e0, reference = 2.007144e-3, relative error = 9.154127 %
- block `displacements (vx,vy,vz) for set NALL and time 0.5000000E+00`, line 33: ours = 0e0, reference = 2.19072e-2, relative error = 99.913756 %
- block `displacements (vx,vy,vz) for set NALL and time 0.5000000E+00`, line 33: ours = 0e0, reference = 9.798248e-4, relative error = 4.468758 %
- block `displacements (vx,vy,vz) for set NALL and time 0.5000000E+00`, line 34: ours = 0e0, reference = 2.189389e-2, relative error = 99.853052 %
- block `displacements (vx,vy,vz) for set NALL and time 0.5000000E+00`, line 34: ours = 0e0, reference = -3.601022e-5, relative error = 0.164234 %
- block `displacements (vx,vy,vz) for set NALL and time 0.5000000E+00`, line 35: ours = 0e0, reference = 2.190304e-2, relative error = 99.894783 %
- block `displacements (vx,vy,vz) for set NALL and time 0.5000000E+00`, line 35: ours = 0e0, reference = -1.051917e-3, relative error = 4.797554 %
- ... 3339 further deviations

### bolt

error: ccx-rs exited with exit status: 1: ccx-rs: warning: *CONTACT PAIR on a 1-D/2-D model: using the equivalent-element path instead of the expanded-solid formulation
ccx-rs: error: solution failed: nonlinear increment 1/1 did not converge in 50 iterations (residual 6.560575354174564e-7)

### boxprofile

fail
- block `REAL PART IMAGINARY PART`, line 14: ours = 2.836475e6, reference = 2.823084e6, relative error = 0.170591 %
- block `REAL PART IMAGINARY PART`, line 15: ours = 7.915178e6, reference = 7.849788e6, relative error = 0.833016 %
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 49: ours = 7.997243e-1, reference = 8.055619e-1, relative error = 0.586544 %
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 49: ours = 7.971596e-1, reference = 8.260396e-1, relative error = 2.901771 %
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 49: ours = 8.093471e-1, reference = 8.255228e-1, relative error = 1.625283 %
- block `DISP`, line 115: ours = 2.9061e-15, reference = 1.10291e-2, relative error = 0.649684 %
- block `DISP`, line 116: ours = 2.9061e-15, reference = -1.10291e-2, relative error = 0.649684 %
- block `DISP`, line 117: ours = 2.9061e-15, reference = -1.10291e-2, relative error = 0.649684 %
- block `DISP`, line 118: ours = 2.9061e-15, reference = 1.10291e-2, relative error = 0.649684 %
- block `DISP`, line 119: ours = 5.64913e-15, reference = 2.20089e-2, relative error = 1.296464 %
- block `DISP`, line 120: ours = 5.64913e-15, reference = -2.20089e-2, relative error = 1.296464 %
- block `DISP`, line 121: ours = 5.64913e-15, reference = -2.20089e-2, relative error = 1.296464 %
- block `DISP`, line 122: ours = 5.64913e-15, reference = 2.20089e-2, relative error = 1.296464 %
- block `DISP`, line 124: ours = -8.78602e-2, reference = -8.99919e-2, relative error = 0.125571 %
- block `DISP`, line 124: ours = 5.64913e-15, reference = -2.20023e-2, relative error = 1.296075 %
- block `DISP`, line 126: ours = -8.78602e-2, reference = -8.99919e-2, relative error = 0.125571 %
- block `DISP`, line 126: ours = 5.64913e-15, reference = 2.20023e-2, relative error = 1.296075 %
- block `DISP`, line 127: ours = 8.49668e-15, reference = 3.21471e-2, relative error = 1.893668 %
- block `DISP`, line 128: ours = 8.49668e-15, reference = -3.21471e-2, relative error = 1.893668 %
- block `DISP`, line 129: ours = 8.49668e-15, reference = -3.21471e-2, relative error = 1.893668 %
- ... 831 further deviations

### changefric

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: nonlinear increment 3/3 did not converge in 50 iterations (residual 1.2067312926083626e0)

### changesurfbeh

fail
- block `size`, line 0: ours = 9.9e1, reference = 1.37e2, relative error = 27.737226 %

### channeljoint1a

fail
- block `size`, line 0: ours = 1.16e2, reference = 1.43e2, relative error = 18.881119 %

### channeljoint3

fail
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 11: ours = 3e4, reference = 3.3e4, relative error = 9.090909 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = 3e4, reference = 3.3e4, relative error = 9.090909 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 15: ours = 3e4, reference = 3.3e4, relative error = 9.090909 %
- block `mass flows for set NALL and time 0.1000000E+01`, line 36: ours = 3e4, reference = 3.3e4, relative error = 9.090909 %
- block `mass flows for set NALL and time 0.1000000E+01`, line 39: ours = 3e4, reference = 3.3e4, relative error = 9.090909 %
- block `mass flows for set NALL and time 0.1000000E+01`, line 40: ours = 3e4, reference = 3.3e4, relative error = 9.090909 %
- block `network pressures (total pressure for gases, static pressure for liquids and fluid depth for channels) for set NALL and time 0.1000000E+01`, line 61: ours = 3.666972e0, reference = 5.63858e0, relative error = 34.966392 %
- block `network pressures (total pressure for gases, static pressure for liquids and fluid depth for channels) for set NALL and time 0.1000000E+01`, line 63: ours = 8e-1, reference = 2.169544e0, relative error = 24.288810 %
- block `network pressures (total pressure for gases, static pressure for liquids and fluid depth for channels) for set NALL and time 0.1000000E+01`, line 69: ours = 2.393985e0, reference = 2.609204e0, relative error = 3.816901 %
- block `network pressures (total pressure for gases, static pressure for liquids and fluid depth for channels) for set NALL and time 0.1000000E+01`, line 71: ours = 2.365315e0, reference = 2.580535e0, relative error = 3.816918 %
- block `network pressures (total pressure for gases, static pressure for liquids and fluid depth for channels) for set NALL and time 0.1000000E+01`, line 73: ours = 2.490021e0, reference = 2.705192e0, relative error = 3.816049 %

### chanson1

error: ccx-rs exceeded the per-case timeout of 1200 s

### circ10dload

fail
- block `size`, line 0: ours = 3.66e2, reference = 2.264e3, relative error = 83.833922 %

### circ10p

fail
- block `size`, line 0: ours = 4.64e2, reference = 4.272e3, relative error = 89.138577 %

### circ10pcent

fail
- block `size`, line 0: ours = 4.61e2, reference = 9.57e2, relative error = 51.828631 %

### circ10pnl

fail
- block `displacements (vx,vy,vz) for set N1 and time 0.1000000E+01`, line 10: ours = -2.124965e-4, reference = -2.026844e-4, relative error = 0.674456 %
- block `displacements (vx,vy,vz) for set N1 and time 0.1000000E+01`, line 10: ours = 1.291309e-3, reference = 1.454817e-3, relative error = 11.239077 %
- block `displacements (vx,vy,vz) for set N1 and time 0.1000000E+01`, line 10: ours = -1.640873e-4, reference = -2.182996e-4, relative error = 3.726400 %
- block `displacements (vx,vy,vz) for set N1 and time 0.1000000E+01`, line 11: ours = -2.124965e-4, reference = -2.026844e-4, relative error = 0.674456 %
- block `displacements (vx,vy,vz) for set N1 and time 0.1000000E+01`, line 11: ours = 1.291309e-3, reference = 1.454817e-3, relative error = 11.239077 %
- block `displacements (vx,vy,vz) for set N1 and time 0.1000000E+01`, line 11: ours = -1.640873e-4, reference = -2.182996e-4, relative error = 3.726400 %
- block `size`, line 0: ours = 3.66e2, reference = 8.1e2, relative error = 54.814815 %

### concretebeam

fail
- block `DISP`, line 1762: ours = 2.13829e-3, reference = 2.34554e-3, relative error = 0.646737 %
- block `DISP`, line 1762: ours = -2.5575e-2, reference = -3.20455e-2, relative error = 20.191603 %
- block `DISP`, line 1763: ours = 1.98796e-3, reference = 2.15535e-3, relative error = 0.522351 %
- block `DISP`, line 1763: ours = -2.55747e-2, reference = -3.20451e-2, relative error = 20.191291 %
- block `DISP`, line 1764: ours = 1.83763e-3, reference = 1.96516e-3, relative error = 0.397965 %
- block `DISP`, line 1764: ours = -2.55745e-2, reference = -3.20447e-2, relative error = 20.190666 %
- block `DISP`, line 1765: ours = 1.83763e-3, reference = 1.96516e-3, relative error = 0.397965 %
- block `DISP`, line 1765: ours = -2.55745e-2, reference = -3.20447e-2, relative error = 20.190666 %
- block `DISP`, line 1766: ours = 1.82093e-3, reference = 1.94402e-3, relative error = 0.384110 %
- block `DISP`, line 1766: ours = -2.55745e-2, reference = -3.20447e-2, relative error = 20.190666 %
- block `DISP`, line 1767: ours = 1.80423e-3, reference = 1.92289e-3, relative error = 0.370286 %
- block `DISP`, line 1767: ours = -2.55744e-2, reference = -3.20446e-2, relative error = 20.190666 %
- block `DISP`, line 1768: ours = 1.80423e-3, reference = 1.92289e-3, relative error = 0.370286 %
- block `DISP`, line 1768: ours = -2.55744e-2, reference = -3.20446e-2, relative error = 20.190666 %
- block `DISP`, line 1769: ours = 1.6372e-3, reference = 1.71157e-3, relative error = 0.232076 %
- block `DISP`, line 1769: ours = -2.55742e-2, reference = -3.20442e-2, relative error = 20.190042 %
- block `DISP`, line 1770: ours = -2.55739e-2, reference = -3.20437e-2, relative error = 20.189418 %
- block `DISP`, line 1771: ours = -2.55739e-2, reference = -3.20437e-2, relative error = 20.189418 %
- block `DISP`, line 1772: ours = -2.55736e-2, reference = -3.20433e-2, relative error = 20.189106 %
- block `DISP`, line 1773: ours = 1.1361e-3, reference = 1.07761e-3, relative error = 0.182522 %
- ... 3619 further deviations

### contact10

fail
- block `size`, line 0: ours = 2.25e2, reference = 2.57e2, relative error = 12.451362 %

### contact12

fail
- block `size`, line 0: ours = 7.03e2, reference = 7.1e2, relative error = 0.985915 %
- block `size`, line 0: ours = 6.63e2, reference = 6.69e2, relative error = 0.896861 %

### contact4bad

error: ccx-rs exited with exit status: 1: ccx-rs: warning: expanded-solid solve failed (singular system: zero or negative pivot at reduced dof 291); falling back to the equivalent-element path
ccx-rs: error: solution failed: singular system: zero or negative pivot at reduced dof 291

### contact4badnl

error: ccx-rs exited with exit status: 1: ccx-rs: warning: expanded-solid solve failed (element type C3D10: non-positive Jacobian determinant -0.01517879985642793); falling back to the equivalent-element path
ccx-rs: error: solution failed: unsupported nonlinear model for element 109: element type S8 has no total-Lagrangian formulation in the nonlinear driver (supported: C3D*, CPS*, CPE*, CAX*; point elements are linear)

### contact4tet

error: ccx-rs exited with exit status: 1: ccx-rs: warning: expanded-solid solve failed (singular system: zero or negative pivot at reduced dof 882); falling back to the equivalent-element path
ccx-rs: error: solution failed: singular system: zero or negative pivot at reduced dof 495

### contact4tetrefine

error: ccx-rs exited with exit status: 1: ccx-rs: warning: expanded-solid solve failed (singular system: zero or negative pivot at reduced dof 882); falling back to the equivalent-element path
ccx-rs: error: solution failed: singular system: zero or negative pivot at reduced dof 495

### contactenergy

fail
- block `size`, line 0: ours = 4.4e1, reference = 8.8e1, relative error = 50.000000 %

### coucylcent2

fail
- block `velocities (vx,vy,vz) for set NRAD and time 0.8000000E-01`, line 8: ours = -8.990543e-1, reference = -8.401963e-1, relative error = 1.961933 %
- block `velocities (vx,vy,vz) for set NRAD and time 0.8000000E-01`, line 9: ours = -1.665774e0, reference = -1.58937e0, relative error = 2.546800 %
- block `velocities (vx,vy,vz) for set NRAD and time 0.8000000E-01`, line 10: ours = -2.35664e0, reference = -2.306406e0, relative error = 1.674467 %
- block `static pressures for set NRAD and time 0.8000000E-01`, line 16: ours = 1.482863e0, reference = 1.512279e0, relative error = 1.491044 %
- block `static pressures for set NRAD and time 0.8000000E-01`, line 17: ours = 1.743514e0, reference = 1.795778e0, relative error = 2.649168 %
- block `static pressures for set NRAD and time 0.8000000E-01`, line 18: ours = 1.862719e0, reference = 1.911574e0, relative error = 2.476372 %
- block `static pressures for set NRAD and time 0.8000000E-01`, line 19: ours = 1.927508e0, reference = 1.972846e0, relative error = 2.298101 %
- block `static temperatures for set NRAD and time 0.8000000E-01`, line 24: ours = 1.467856e0, reference = 1.502701e0, relative error = 2.254620 %
- block `static temperatures for set NRAD and time 0.8000000E-01`, line 25: ours = 1.461581e0, reference = 1.545493e0, relative error = 5.429465 %
- block `static temperatures for set NRAD and time 0.8000000E-01`, line 26: ours = 1.268664e0, reference = 1.34297e0, relative error = 4.807916 %

### coupling10

fail
- block `total surface force (fx,fy,fz) and moment about the origin(mx,my,mz)`, line 14: ours = 1.314433e2, reference = 1.126689e2, relative error = 16.663338 %
- block `total surface force (fx,fy,fz) and moment about the origin(mx,my,mz)`, line 14: ours = 8.287246e-5, reference = -6.769829e1, relative error = 60.086122 %
- block `moment about the center of gravity(mx,my,mz)`, line 22: ours = 1.314433e2, reference = 1.126689e2, relative error = 16.663338 %
- block `moment about the center of gravity(mx,my,mz)`, line 22: ours = 8.287213e-5, reference = -6.769829e1, relative error = 60.086122 %
- block `area, normal force (+ = tension), shear force (size), torque and bending moment (size)`, line 26: ours = 6.474029e1, reference = -1.139631e-5, relative error = 49.253405 %
- block `area, normal force (+ = tension), shear force (size), torque and bending moment (size)`, line 26: ours = 1.143942e2, reference = 1.314433e2, relative error = 12.970688 %

### coupling13

fail
- block `DISP`, line 973: ours = 3.53778e-4, reference = 3.61012e-4, relative error = 2.002774 %
- block `DISP`, line 973: ours = -4.59729e-6, reference = -5.38703e-6, relative error = 0.218644 %
- block `DISP`, line 974: ours = 3.54255e-4, reference = 3.61043e-4, relative error = 1.879296 %
- block `DISP`, line 974: ours = -4.27596e-6, reference = -4.98747e-6, relative error = 0.196986 %
- block `DISP`, line 975: ours = 3.54214e-4, reference = 3.61043e-4, relative error = 1.890648 %
- block `DISP`, line 975: ours = -4.25869e-6, reference = -4.9448e-6, relative error = 0.189953 %
- block `DISP`, line 976: ours = 3.53731e-4, reference = 3.61012e-4, relative error = 2.015786 %
- block `DISP`, line 976: ours = -4.57919e-6, reference = -5.34095e-6, relative error = 0.210898 %
- block `DISP`, line 977: ours = 1.77015e-4, reference = 1.77898e-4, relative error = 0.244464 %
- block `DISP`, line 978: ours = 1.77127e-4, reference = 1.77951e-4, relative error = 0.228129 %
- block `DISP`, line 979: ours = 1.77117e-4, reference = 1.77951e-4, relative error = 0.230898 %
- block `DISP`, line 980: ours = 1.77001e-4, reference = 1.77898e-4, relative error = 0.248340 %
- block `DISP`, line 981: ours = 3.53976e-4, reference = 3.61028e-4, relative error = 1.952386 %
- block `DISP`, line 981: ours = -4.43618e-6, reference = -5.18727e-6, relative error = 0.207944 %
- block `DISP`, line 982: ours = 3.5424e-4, reference = 3.61043e-4, relative error = 1.883449 %
- block `DISP`, line 982: ours = -4.27515e-6, reference = -4.97547e-6, relative error = 0.193888 %
- block `DISP`, line 983: ours = 3.53928e-4, reference = 3.61028e-4, relative error = 1.965675 %
- block `DISP`, line 983: ours = -4.41875e-6, reference = -5.14289e-6, relative error = 0.200482 %
- block `DISP`, line 984: ours = 3.53739e-4, reference = 3.61012e-4, relative error = 2.013571 %
- block `DISP`, line 984: ours = -4.58295e-6, reference = -5.37408e-6, relative error = 0.219029 %
- ... 597 further deviations

### coupling14

fail
- block `DISP`, line 973: ours = 1.93407e-3, reference = 1.8963e-3, relative error = 1.991773 %
- block `DISP`, line 974: ours = 1.78888e-3, reference = 1.75394e-3, relative error = 1.842535 %
- block `DISP`, line 975: ours = -2.33031e-4, reference = -2.28477e-4, relative error = 0.240152 %
- block `DISP`, line 975: ours = 1.77358e-3, reference = 1.73894e-3, relative error = 1.826715 %
- block `DISP`, line 976: ours = -2.52013e-4, reference = -2.47093e-4, relative error = 0.259453 %
- block `DISP`, line 976: ours = 1.91778e-3, reference = 1.88033e-3, relative error = 1.974898 %
- block `DISP`, line 977: ours = 9.84439e-4, reference = 9.46681e-4, relative error = 1.991141 %
- block `DISP`, line 978: ours = 9.10559e-4, reference = 8.75637e-4, relative error = 1.841586 %
- block `DISP`, line 979: ours = -1.18775e-4, reference = -1.14223e-4, relative error = 0.240046 %
- block `DISP`, line 979: ours = 9.02765e-4, reference = 8.68146e-4, relative error = 1.825608 %
- block `DISP`, line 980: ours = -1.28417e-4, reference = -1.23496e-4, relative error = 0.259505 %
- block `DISP`, line 980: ours = 9.76022e-4, reference = 9.38596e-4, relative error = 1.973633 %
- block `DISP`, line 981: ours = 1.86154e-3, reference = 1.82518e-3, relative error = 1.917418 %
- block `DISP`, line 982: ours = -1.1669e-4, reference = -1.14413e-4, relative error = 0.120076 %
- block `DISP`, line 982: ours = 1.78504e-3, reference = 1.75018e-3, relative error = 1.838317 %
- block `DISP`, line 983: ours = -2.42517e-4, reference = -2.3778e-4, relative error = 0.249802 %
- block `DISP`, line 983: ours = 1.84571e-3, reference = 1.80966e-3, relative error = 1.901071 %
- block `DISP`, line 984: ours = -1.26193e-4, reference = -1.23732e-4, relative error = 0.129779 %
- block `DISP`, line 984: ours = 1.93004e-3, reference = 1.89235e-3, relative error = 1.987555 %
- block `DISP`, line 985: ours = 1.45611e-3, reference = 1.41811e-3, relative error = 2.003902 %
- ... 802 further deviations

### coupling3

fail
- block `total surface force (fx,fy,fz) and moment about the origin(mx,my,mz)`, line 14: ours = 1.387976e1, reference = 1.438206e1, relative error = 3.492546 %
- block `moment about the center of gravity(mx,my,mz)`, line 22: ours = 1.387976e1, reference = 1.438206e1, relative error = 3.492546 %
- block `area, normal force (+ = tension), shear force (size), torque and bending moment (size)`, line 26: ours = 1.387976e1, reference = 1.438206e1, relative error = 3.492546 %

### coupling7

fail
- block `total surface force (fx,fy,fz) and moment about the origin(mx,my,mz)`, line 14: ours = 9.057413e-9, reference = 3.896208e3, relative error = 60.086071 %
- block `total surface force (fx,fy,fz) and moment about the origin(mx,my,mz)`, line 14: ours = -5.728608e-9, reference = -2.312818e3, relative error = 35.667538 %
- block `total surface force (fx,fy,fz) and moment about the origin(mx,my,mz)`, line 14: ours = 7.910545e3, reference = 6.484378e3, relative error = 21.993891 %
- block `total surface force (fx,fy,fz) and moment about the origin(mx,my,mz)`, line 14: ours = -1.472008e4, reference = 2.859464e3, relative error = 271.106095 %
- block `total surface force (fx,fy,fz) and moment about the origin(mx,my,mz)`, line 14: ours = -3.515554e4, reference = -3.820871e3, relative error = 483.233226 %
- block `total surface force (fx,fy,fz) and moment about the origin(mx,my,mz)`, line 14: ours = 1.314434e2, reference = -2.920597e3, relative error = 47.067589 %
- block `moment about the center of gravity(mx,my,mz)`, line 22: ours = 2.705924e-2, reference = 6.47403e1, relative error = 60.060978 %
- block `moment about the center of gravity(mx,my,mz)`, line 22: ours = 4.539556e-2, reference = -3.843032e1, relative error = 35.709679 %
- block `moment about the center of gravity(mx,my,mz)`, line 22: ours = 1.314434e2, reference = 1.077459e2, relative error = 21.993876 %
- block `area, normal force (+ = tension), shear force (size), torque and bending moment (size)`, line 26: ours = 6.484378e3, reference = 7.910545e3, relative error = 18.028682 %
- block `area, normal force (+ = tension), shear force (size), torque and bending moment (size)`, line 26: ours = 4.530956e3, reference = 1.986887e-3, relative error = 57.277394 %
- block `area, normal force (+ = tension), shear force (size), torque and bending moment (size)`, line 26: ours = 1.077459e2, reference = 1.314435e2, relative error = 0.299570 %
- block `area, normal force (+ = tension), shear force (size), torque and bending moment (size)`, line 26: ours = 7.528733e1, reference = 3.301236e-5, relative error = 0.951733 %

### couseg2

error: ccx-rs exited with exit status: 1: ccx-rs: error: cyclic symmetry conversion failed: invalid multi-point constraint: *TIE 'T1': cyclic symmetry: cyclic symmetry needs at least one sector, got 0

### cubef2f1

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: element error: nonlinear iteration failed: singular tangent matrix at iteration 1

### cubef2f2

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: element error: nonlinear iteration failed: singular tangent matrix at iteration 1

### cubes

fail
- block `size`, line 0: ours = 2.06e2, reference = 2.56e2, relative error = 19.531250 %

### cubesmortar

fail
- block `size`, line 0: ours = 1.61e2, reference = 1.79e2, relative error = 10.055866 %

### cubesmortar2

fail
- block `size`, line 0: ours = 1.61e2, reference = 1.79e2, relative error = 10.055866 %

### cubespring

fail
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 30: ours = -7.233897e-5, reference = -7.141079e-5, relative error = 0.106459 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 31: ours = 1.09207e-5, reference = 1.193178e-5, relative error = 0.115968 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 32: ours = -1.545938e-4, reference = -1.533555e-4, relative error = 0.142029 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 32: ours = -1.798451e-4, reference = -1.81107e-4, relative error = 0.144736 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 32: ours = -9.189509e-5, reference = -8.928028e-5, relative error = 0.299910 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 33: ours = -1.46079e-4, reference = -1.451625e-4, relative error = 0.105120 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 39: ours = -4.213758e-5, reference = -4.036758e-5, relative error = 0.203013 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 40: ours = -1.551306e-4, reference = -1.531908e-4, relative error = 0.222489 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 40: ours = -1.885478e-4, reference = -1.894396e-4, relative error = 0.102287 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 40: ours = -1.72069e-4, reference = -1.666889e-4, relative error = 0.617080 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 41: ours = -1.461651e-4, reference = -1.451114e-4, relative error = 0.120856 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 41: ours = -3.876545e-5, reference = -3.737279e-5, relative error = 0.159734 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 46: ours = 1.09207e-5, reference = 1.193178e-5, relative error = 0.115968 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 47: ours = -7.233897e-5, reference = -7.141079e-5, relative error = 0.106459 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 48: ours = -1.46079e-4, reference = -1.451625e-4, relative error = 0.105120 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 49: ours = -1.798451e-4, reference = -1.81107e-4, relative error = 0.144736 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 49: ours = -1.545938e-4, reference = -1.533555e-4, relative error = 0.142029 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 49: ours = -9.189509e-5, reference = -8.928028e-5, relative error = 0.299910 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 52: ours = -1.611247e-4, reference = -1.62411e-4, relative error = 0.147534 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 53: ours = -1.829487e-4, reference = -1.818818e-4, relative error = 0.122370 %
- ... 857 further deviations

### cycliccontact

error: ccx-rs exceeded the per-case timeout of 1200 s

### cyl

fail
- block `total surface force (fx,fy,fz) and moment about the origin(mx,my,mz)`, line 14: ours = 4.050922e1, reference = 7.35889e1, relative error = 44.951997 %
- block `moment about the center of gravity(mx,my,mz)`, line 22: ours = 4.050922e1, reference = 7.35889e1, relative error = 44.951997 %
- block `area, normal force (+ = tension), shear force (size), torque and bending moment (size)`, line 26: ours = 4.050922e1, reference = 7.35889e1, relative error = 44.951997 %
- block `DISP`, line 1705: ours = -6.02142e-4, reference = -1.01627e-3, relative error = 3.764800 %
- block `DISP`, line 1705: ours = 1.90194e-4, reference = 4.20952e-4, relative error = 2.097800 %
- block `DISP`, line 1706: ours = -6.38499e-4, reference = -1.1e-3, relative error = 4.195464 %
- block `DISP`, line 1709: ours = -5.57812e-4, reference = -9.2388e-4, relative error = 3.327891 %
- block `DISP`, line 1709: ours = 1.72281e-4, reference = 3.82683e-4, relative error = 1.912745 %
- block `DISP`, line 1710: ours = -5.93658e-4, reference = -1e-3, relative error = 3.694018 %
- block `DISP`, line 1712: ours = -2.96575e-4, reference = -5.08134e-4, relative error = 1.923264 %
- block `DISP`, line 1712: ours = 1.00069e-4, reference = 2.10476e-4, relative error = 1.003700 %
- block `DISP`, line 1713: ours = -6.29741e-4, reference = -1.07886e-3, relative error = 4.082900 %
- block `DISP`, line 1713: ours = 9.52805e-5, reference = 2.14599e-4, relative error = 1.084714 %
- block `DISP`, line 1714: ours = -3.15975e-4, reference = -5.5e-4, relative error = 2.127500 %
- block `DISP`, line 1717: ours = -5.80005e-4, reference = -9.70074e-4, relative error = 3.546082 %
- block `DISP`, line 1717: ours = 1.81177e-4, reference = 4.01818e-4, relative error = 2.005827 %
- block `DISP`, line 1718: ours = -6.16083e-4, reference = -1.05e-3, relative error = 3.944700 %
- block `DISP`, line 1720: ours = -2.73751e-4, reference = -4.6194e-4, relative error = 1.710809 %
- block `DISP`, line 1720: ours = 9.12745e-5, reference = 1.91342e-4, relative error = 0.909705 %
- block `DISP`, line 1721: ours = -5.84946e-4, reference = -9.80785e-4, relative error = 3.598536 %
- ... 1949 further deviations

### dam

fail
- block `temperatures for set NALL and time 0.1000000E+01`, line 10: ours = 8.532446e0, reference = 8.515679e0, relative error = 0.196464 %
- block `temperatures for set NALL and time 0.1000000E+01`, line 11: ours = 8.53209e0, reference = 8.512303e0, relative error = 0.231850 %
- block `temperatures for set NALL and time 0.1000000E+01`, line 12: ours = 8.531809e0, reference = 8.51136e0, relative error = 0.239607 %
- block `temperatures for set NALL and time 0.1000000E+01`, line 13: ours = 8.532207e0, reference = 8.51487e0, relative error = 0.203143 %
- block `temperatures for set NALL and time 0.1000000E+01`, line 14: ours = 8.532278e0, reference = 8.514082e0, relative error = 0.213208 %
- block `temperatures for set NALL and time 0.1000000E+01`, line 15: ours = 8.532013e0, reference = 8.512043e0, relative error = 0.233994 %
- block `temperatures for set NALL and time 0.1000000E+01`, line 16: ours = 8.532019e0, reference = 8.513209e0, relative error = 0.220402 %
- block `temperatures for set NALL and time 0.1000000E+01`, line 17: ours = 8.53238e0, reference = 8.515457e0, relative error = 0.198292 %
- block `temperatures for set NALL and time 0.1000000E+01`, line 18: ours = 8.531118e0, reference = 8.509091e0, relative error = 0.258097 %
- block `temperatures for set NALL and time 0.1000000E+01`, line 19: ours = 8.531621e0, reference = 8.512916e0, relative error = 0.219172 %
- block `temperatures for set NALL and time 0.1000000E+01`, line 20: ours = 8.531505e0, reference = 8.510352e0, relative error = 0.247856 %
- block `temperatures for set NALL and time 0.1000000E+01`, line 21: ours = 8.531383e0, reference = 8.511104e0, relative error = 0.237615 %
- block `temperatures for set NALL and time 0.1000000E+01`, line 22: ours = 8.531949e0, reference = 8.514004e0, relative error = 0.210267 %
- block `temperatures for set NALL and time 0.1000000E+01`, line 23: ours = 8.530135e0, reference = 8.505982e0, relative error = 0.283008 %
- block `temperatures for set NALL and time 0.1000000E+01`, line 24: ours = 8.530784e0, reference = 8.510225e0, relative error = 0.240896 %
- block `temperatures for set NALL and time 0.1000000E+01`, line 25: ours = 8.530659e0, reference = 8.507621e0, relative error = 0.269943 %
- block `temperatures for set NALL and time 0.1000000E+01`, line 26: ours = 8.530477e0, reference = 8.508212e0, relative error = 0.260885 %
- block `temperatures for set NALL and time 0.1000000E+01`, line 27: ours = 8.531231e0, reference = 8.511646e0, relative error = 0.229483 %
- block `temperatures for set NALL and time 0.1000000E+01`, line 28: ours = 8.528903e0, reference = 8.502307e0, relative error = 0.311633 %
- block `temperatures for set NALL and time 0.1000000E+01`, line 29: ours = 8.529731e0, reference = 8.507026e0, relative error = 0.266041 %
- ... 971 further deviations

### dashpot1

missing reference

### dashpot2

missing reference

### dashpot3

missing reference

### disconnect

fail
- block `DISP`, line 91: ours = -8.27199e-6, reference = -1.80556e-5, relative error = 3.552290 %
- block `DISP`, line 92: ours = 8.27199e-6, reference = 1.80556e-5, relative error = 3.552290 %
- block `DISP`, line 93: ours = 8.27199e-6, reference = 1.80556e-5, relative error = 3.552290 %
- block `DISP`, line 94: ours = -8.27199e-6, reference = -1.80556e-5, relative error = 3.552290 %
- block `DISP`, line 95: ours = 3.54035e-6, reference = 2.77778e-6, relative error = 0.276878 %
- block `DISP`, line 95: ours = 1.07025e-4, reference = 2.75417e-4, relative error = 61.140743 %
- block `DISP`, line 96: ours = -3.54035e-6, reference = -2.77778e-6, relative error = 0.276878 %
- block `DISP`, line 96: ours = 1.07025e-4, reference = 2.75417e-4, relative error = 61.140743 %
- block `DISP`, line 97: ours = -3.54035e-6, reference = -2.77778e-6, relative error = 0.276878 %
- block `DISP`, line 97: ours = 1.07025e-4, reference = 2.75417e-4, relative error = 61.140743 %
- block `DISP`, line 98: ours = 3.54035e-6, reference = 2.77778e-6, relative error = 0.276878 %
- block `DISP`, line 98: ours = 1.07025e-4, reference = 2.75417e-4, relative error = 61.140743 %
- block `DISP`, line 99: ours = 7.3802e-6, reference = 1.52778e-5, relative error = 2.867506 %
- block `DISP`, line 99: ours = 4.46615e-5, reference = 1.79375e-4, relative error = 48.912558 %
- block `DISP`, line 100: ours = -7.3802e-6, reference = -1.52778e-5, relative error = 2.867506 %
- block `DISP`, line 100: ours = 4.46615e-5, reference = 1.79375e-4, relative error = 48.912558 %
- block `DISP`, line 101: ours = -7.3802e-6, reference = -1.52778e-5, relative error = 2.867506 %
- block `DISP`, line 101: ours = 4.46615e-5, reference = 1.79375e-4, relative error = 48.912558 %
- block `DISP`, line 102: ours = 7.3802e-6, reference = 1.52778e-5, relative error = 2.867506 %
- block `DISP`, line 102: ours = 4.46615e-5, reference = 1.79375e-4, relative error = 48.912558 %
- ... 64 further deviations

### disk2

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: singular system: zero or negative pivot at reduced dof 87

### dist

fail
- block `displacements (vx,vy,vz) for set N1 and time 0.7000000E+00`, line 58: ours = 5.666159e-3, reference = -1.789551e-2, relative error = 11.782136 %
- block `displacements (vx,vy,vz) for set N1 and time 0.7000000E+00`, line 58: ours = 2.346291e-1, reference = 1.999779e-1, relative error = 17.327515 %
- block `displacements (vx,vy,vz) for set N1 and time 0.8000000E+00`, line 66: ours = 6.45469e-3, reference = -3.341331e-2, relative error = 19.941707 %
- block `displacements (vx,vy,vz) for set N1 and time 0.8000000E+00`, line 66: ours = 2.663519e-1, reference = 1.999227e-1, relative error = 33.227442 %
- block `displacements (vx,vy,vz) for set N1 and time 0.9000000E+00`, line 74: ours = 7.23743e-3, reference = -4.489623e-2, relative error = 26.085050 %
- block `displacements (vx,vy,vz) for set N1 and time 0.9000000E+00`, line 74: ours = 2.976715e-1, reference = 1.998603e-1, relative error = 48.939784 %
- block `displacements (vx,vy,vz) for set N1 and time 0.1000000E+01`, line 82: ours = 8.01435e-3, reference = -5.353642e-2, relative error = 30.806006 %
- block `displacements (vx,vy,vz) for set N1 and time 0.1000000E+01`, line 82: ours = 3.286013e-1, reference = 1.998012e-1, relative error = 64.464127 %
- block `displacements (vx,vy,vz) for set N1 and time 0.1100000E+01`, line 93: ours = 7.23743e-3, reference = -4.519536e-2, relative error = 26.234982 %
- block `displacements (vx,vy,vz) for set N1 and time 0.1100000E+01`, line 93: ours = 2.976715e-1, reference = 1.998583e-1, relative error = 48.941275 %
- block `displacements (vx,vy,vz) for set N1 and time 0.1200000E+01`, line 101: ours = 6.45469e-3, reference = -3.371645e-2, relative error = 20.093487 %
- block `displacements (vx,vy,vz) for set N1 and time 0.1200000E+01`, line 101: ours = 2.663519e-1, reference = 1.999212e-1, relative error = 33.228442 %
- block `displacements (vx,vy,vz) for set N1 and time 0.1300000E+01`, line 109: ours = 5.666159e-3, reference = -1.815773e-2, relative error = 11.913303 %
- block `displacements (vx,vy,vz) for set N1 and time 0.1300000E+01`, line 109: ours = 2.346291e-1, reference = 1.999772e-1, relative error = 17.327925 %
- block `displacements (vx,vy,vz) for set N1 and time 0.1400000E+01`, line 117: ours = 4.871914e-3, reference = 2.899069e-3, relative error = 0.986425 %
- block `displacements (vx,vy,vz) for set N1 and time 0.1400000E+01`, line 117: ours = 2.024892e-1, reference = 1.999994e-1, relative error = 1.244904 %
- block `displacements (vx,vy,vz) for set N1 and time 0.1500000E+01`, line 125: ours = 4.072083e-3, reference = 3.196942e-2, relative error = 13.953608 %
- block `displacements (vx,vy,vz) for set N1 and time 0.1500000E+01`, line 125: ours = 1.699174e-1, reference = 1.999292e-1, relative error = 15.011214 %
- block `displacements (vx,vy,vz) for set N1 and time 0.2000000E+01`, line 165: ours = -8.984873e-16, reference = 4.546498e-8, relative error = 100.000002 %
- block `displacements (vx,vy,vz) for set N1 and time 0.2000000E+01`, line 165: ours = -1.1523e-16, reference = 8.94118e-9, relative error = 19.666082 %

### dloadlin20f

missing reference

### dloadlinI

fail
- block `size`, line 0: ours = 7.7e2, reference = 1.4e2, relative error = 450.000000 %

### dloadlinIf

missing reference

### edgeload

fail
- block `displacements (vx,vy,vz) for set MIDBOT and time 0.1000000E+01`, line 10: ours = 6.446767e-7, reference = 1.259921e-6, relative error = 27.344228 %
- block `displacements (vx,vy,vz) for set MIDBOT and time 0.1000000E+01`, line 10: ours = -1.739278e-6, reference = -2.249926e-6, relative error = 22.695497 %
- block `displacements (vx,vy,vz) for set MIDBOT and time 0.1000000E+01`, line 11: ours = 7.921164e-7, reference = 1.079911e-6, relative error = 12.790888 %
- block `displacements (vx,vy,vz) for set MIDBOT and time 0.1000000E+01`, line 11: ours = -2.10005e-6, reference = -2.249942e-6, relative error = 6.661876 %
- block `displacements (vx,vy,vz) for set MIDBOT and time 0.1000000E+01`, line 12: ours = 7.38979e-7, reference = 8.999344e-7, relative error = 7.153583 %
- block `displacements (vx,vy,vz) for set MIDBOT and time 0.1000000E+01`, line 12: ours = -2.221492e-6, reference = -2.24998e-6, relative error = 1.266135 %
- block `displacements (vx,vy,vz) for set MIDBOT and time 0.1000000E+01`, line 13: ours = 6.357587e-7, reference = 7.199564e-7, relative error = 3.742125 %
- block `displacements (vx,vy,vz) for set MIDBOT and time 0.1000000E+01`, line 13: ours = -2.26239e-6, reference = -2.249993e-6, relative error = 0.550979 %
- block `displacements (vx,vy,vz) for set MIDBOT and time 0.1000000E+01`, line 14: ours = 4.979741e-7, reference = 5.399715e-7, relative error = 1.866554 %
- block `displacements (vx,vy,vz) for set MIDBOT and time 0.1000000E+01`, line 14: ours = -2.273709e-6, reference = -2.249996e-6, relative error = 1.053913 %
- block `displacements (vx,vy,vz) for set MIDBOT and time 0.1000000E+01`, line 15: ours = 3.411323e-7, reference = 3.599829e-7, relative error = 0.837806 %
- block `displacements (vx,vy,vz) for set MIDBOT and time 0.1000000E+01`, line 15: ours = -2.273399e-6, reference = -2.249997e-6, relative error = 1.040090 %
- block `displacements (vx,vy,vz) for set MIDBOT and time 0.1000000E+01`, line 16: ours = 1.730442e-7, reference = 1.79992e-7, relative error = 0.308792 %
- block `displacements (vx,vy,vz) for set MIDBOT and time 0.1000000E+01`, line 16: ours = -2.270689e-6, reference = -2.249997e-6, relative error = 0.919646 %
- block `displacements (vx,vy,vz) for set MIDBOT and time 0.1000000E+01`, line 17: ours = -2.269422e-6, reference = -2.249997e-6, relative error = 0.863334 %
- block `displacements (vx,vy,vz) for set MIDBOT and time 0.1000000E+01`, line 18: ours = -1.730442e-7, reference = -1.79992e-7, relative error = 0.308792 %
- block `displacements (vx,vy,vz) for set MIDBOT and time 0.1000000E+01`, line 18: ours = -2.270689e-6, reference = -2.249997e-6, relative error = 0.919646 %
- block `displacements (vx,vy,vz) for set MIDBOT and time 0.1000000E+01`, line 19: ours = -3.411323e-7, reference = -3.599829e-7, relative error = 0.837806 %
- block `displacements (vx,vy,vz) for set MIDBOT and time 0.1000000E+01`, line 19: ours = -2.273399e-6, reference = -2.249997e-6, relative error = 1.040090 %
- block `displacements (vx,vy,vz) for set MIDBOT and time 0.1000000E+01`, line 20: ours = -4.979741e-7, reference = -5.399715e-7, relative error = 1.866554 %
- ... 17183 further deviations

### equrem1

fail
- block `displacements (vx,vy,vz) for set N2 and time 0.2100000E-06`, line 153: ours = 4.114853e-7, reference = 3.904613e-7, relative error = 1.095361 %
- block `displacements (vx,vy,vz) for set N2 and time 0.2100000E-06`, line 153: ours = 2.010651e-6, reference = 1.919367e-6, relative error = 4.755943 %
- block `displacements (vx,vy,vz) for set N2 and time 0.2200000E-06`, line 160: ours = -4.300489e-7, reference = -4.323006e-7, relative error = 0.125657 %
- block `displacements (vx,vy,vz) for set N2 and time 0.2200000E-06`, line 160: ours = 4.404396e-7, reference = 3.15638e-7, relative error = 6.964604 %
- block `displacements (vx,vy,vz) for set N2 and time 0.2200000E-06`, line 160: ours = 2.040795e-6, reference = 1.791941e-6, relative error = 13.887399 %
- block `displacements (vx,vy,vz) for set N2 and time 0.2300000E-06`, line 167: ours = -3.705906e-7, reference = -3.831536e-7, relative error = 0.732417 %
- block `displacements (vx,vy,vz) for set N2 and time 0.2300000E-06`, line 167: ours = 3.999859e-7, reference = 6.10606e-8, relative error = 19.759194 %
- block `displacements (vx,vy,vz) for set N2 and time 0.2300000E-06`, line 167: ours = 1.931058e-6, reference = 1.715279e-6, relative error = 12.579819 %
- block `displacements (vx,vy,vz) for set N2 and time 0.2400000E-06`, line 174: ours = -3.167156e-7, reference = -3.595257e-7, relative error = 2.239551 %
- block `displacements (vx,vy,vz) for set N2 and time 0.2400000E-06`, line 174: ours = 3.108158e-7, reference = -2.316646e-7, relative error = 28.379115 %
- block `displacements (vx,vy,vz) for set N2 and time 0.2400000E-06`, line 174: ours = 1.702003e-6, reference = 1.911548e-6, relative error = 10.962058 %
- block `displacements (vx,vy,vz) for set N2 and time 0.2500000E-06`, line 181: ours = -2.894069e-7, reference = -3.897946e-7, relative error = 4.115254 %
- block `displacements (vx,vy,vz) for set N2 and time 0.2500000E-06`, line 181: ours = 2.179846e-7, reference = -3.03212e-7, relative error = 21.365726 %
- block `displacements (vx,vy,vz) for set N2 and time 0.2500000E-06`, line 181: ours = 1.391576e-6, reference = 2.439405e-6, relative error = 42.954286 %
- block `displacements (vx,vy,vz) for set N2 and time 0.2600000E-06`, line 188: ours = -2.890513e-7, reference = -4.608971e-7, relative error = 5.331516 %
- block `displacements (vx,vy,vz) for set N2 and time 0.2600000E-06`, line 188: ours = 1.518052e-7, reference = -4.112984e-8, relative error = 5.985810 %
- block `displacements (vx,vy,vz) for set N2 and time 0.2600000E-06`, line 188: ours = 1.057699e-6, reference = 3.223207e-6, relative error = 67.184888 %
- block `displacements (vx,vy,vz) for set N2 and time 0.2700000E-06`, line 195: ours = -2.977307e-7, reference = -5.175712e-7, relative error = 5.318905 %
- block `displacements (vx,vy,vz) for set N2 and time 0.2700000E-06`, line 195: ours = 1.094569e-7, reference = 3.701615e-7, relative error = 6.307587 %
- block `displacements (vx,vy,vz) for set N2 and time 0.2700000E-06`, line 195: ours = 7.708518e-7, reference = 4.133191e-6, relative error = 81.349717 %
- ... 61 further deviations

### equrem2

fail
- block `ENER`, line 40: ours = 2.59394e-8, reference = 2.5911e-8, relative error = 0.109606 %
- block `ENER`, line 106: ours = 9.89438e-8, reference = 9.91111e-8, relative error = 0.168800 %
- block `ENER`, line 124: ours = 6.88133e-9, reference = 6.83827e-9, relative error = 0.629691 %
- block `ENER`, line 160: ours = 6.0387e-6, reference = 1.63384e-5, relative error = 63.039833 %
- block `ENER`, line 166: ours = -2.83581e-7, reference = 1.00093e-5, relative error = 102.833175 %
- block `ENER`, line 172: ours = -6.01733e-7, reference = 9.68903e-6, relative error = 106.210457 %
- block `ENER`, line 178: ours = -7.25427e-8, reference = 1.02203e-5, relative error = 100.709790 %
- block `ENER`, line 184: ours = 6.67841e-7, reference = 1.0957e-5, relative error = 93.904892 %
- block `ENER`, line 190: ours = 1.15443e-6, reference = 1.14484e-5, relative error = 89.916233 %
- block `ENER`, line 196: ours = 4.23982e-6, reference = 1.45324e-5, relative error = 70.825053 %
- block `ENER`, line 202: ours = 7.80761e-6, reference = 1.80996e-5, relative error = 56.863080 %
- block `ENER`, line 208: ours = 6.24302e-6, reference = 1.65338e-5, relative error = 62.240864 %
- block `ENER`, line 214: ours = 2.61527e-6, reference = 1.29034e-5, relative error = 79.731931 %
- block `ENER`, line 220: ours = -3.62533e-7, reference = 9.93203e-6, relative error = 103.650140 %
- block `ENER`, line 226: ours = -1.23715e-6, reference = 9.05631e-6, relative error = 113.660641 %
- block `ENER`, line 232: ours = -2.00469e-6, reference = 8.28813e-6, relative error = 124.187483 %
- block `ENER`, line 238: ours = -1.87491e-6, reference = 8.41406e-6, relative error = 122.283060 %
- block `ENER`, line 244: ours = 4.84786e-6, reference = 1.51264e-5, relative error = 67.951000 %
- block `ENER`, line 250: ours = 7.86121e-6, reference = 1.81528e-5, relative error = 56.694229 %
- block `ENER`, line 256: ours = 3.38521e-7, reference = 1.06426e-5, relative error = 96.819189 %
- ... 3 further deviations

### equrem3

fail
- block `ENER`, line 40: ours = 2.59394e-8, reference = 2.5911e-8, relative error = 0.109606 %
- block `ENER`, line 106: ours = 9.89438e-8, reference = 9.91111e-8, relative error = 0.168800 %
- block `ENER`, line 124: ours = 6.88133e-9, reference = 6.83827e-9, relative error = 0.629691 %
- block `ENER`, line 160: ours = 6.0387e-6, reference = 1.63384e-5, relative error = 63.039833 %
- block `ENER`, line 166: ours = -2.83581e-7, reference = 1.00093e-5, relative error = 102.833175 %
- block `ENER`, line 172: ours = -6.01733e-7, reference = 9.68903e-6, relative error = 106.210457 %
- block `ENER`, line 178: ours = -7.25427e-8, reference = 1.02203e-5, relative error = 100.709790 %
- block `ENER`, line 184: ours = 6.67841e-7, reference = 1.0957e-5, relative error = 93.904892 %
- block `ENER`, line 190: ours = 1.15443e-6, reference = 1.14484e-5, relative error = 89.916233 %
- block `ENER`, line 196: ours = 4.23982e-6, reference = 1.45324e-5, relative error = 70.825053 %
- block `ENER`, line 202: ours = 7.80761e-6, reference = 1.80996e-5, relative error = 56.863080 %
- block `ENER`, line 208: ours = 6.24302e-6, reference = 1.65338e-5, relative error = 62.240864 %
- block `ENER`, line 214: ours = 2.61527e-6, reference = 1.29034e-5, relative error = 79.731931 %
- block `ENER`, line 220: ours = -3.62533e-7, reference = 9.93203e-6, relative error = 103.650140 %
- block `ENER`, line 226: ours = -1.23715e-6, reference = 9.05631e-6, relative error = 113.660641 %
- block `ENER`, line 232: ours = -2.00469e-6, reference = 8.28813e-6, relative error = 124.187483 %
- block `ENER`, line 238: ours = -1.87491e-6, reference = 8.41406e-6, relative error = 122.283060 %
- block `ENER`, line 244: ours = 4.84786e-6, reference = 1.51264e-5, relative error = 67.951000 %
- block `ENER`, line 250: ours = 7.86121e-6, reference = 1.81528e-5, relative error = 56.694229 %
- block `ENER`, line 256: ours = 3.38521e-7, reference = 1.06426e-5, relative error = 96.819189 %
- ... 3 further deviations

### equrem4

fail
- block `size`, line 0: ours = 1.811e3, reference = 1.803e3, relative error = 0.443705 %

### freq_test

fail
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 64: ours = 6.233716e-3, reference = 4.010029e-8, relative error = 0.623770 %
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 64: ours = 9.543967e-1, reference = 9.569231e-1, relative error = 0.252803 %
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 64: ours = 9.482489e-1, reference = 9.511681e-1, relative error = 0.292109 %
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 64: ours = 8.193462e-1, reference = 8.180613e-1, relative error = 0.128573 %
- block `size`, line 0: ours = 1.46e2, reference = 1.263e3, relative error = 88.440222 %

### fricloop

fail
- block `size`, line 0: ours = 2.113e3, reference = 3.001e3, relative error = 29.590137 %

### friction1

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: nonlinear increment 1/1 did not converge in 50 iterations (residual 1.9027078094317073e-4)

### friction2

fail
- block `size`, line 0: ours = 0e0, reference = 8e1, relative error = 100.000000 %

### friction3

fail
- block `size`, line 0: ours = 0e0, reference = 6e1, relative error = 100.000000 %

### fullseg

error: ccx-rs exited with exit status: 1: ccx-rs: error: cyclic symmetry conversion failed: invalid multi-point constraint: *TIE 'T1': cyclic symmetry pairing incomplete: 91 dependent node(s) have no counterpart (first: Some(46))

### furnace

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: singular system: zero or negative pivot at reduced dof 0

### green1

fail
- block `size`, line 0: ours = 6.43e2, reference = 6.48e2, relative error = 0.771605 %

### green2

fail
- block `size`, line 0: ours = 1.45e3, reference = 1.455e3, relative error = 0.343643 %

### green3

fail
- block `size`, line 0: ours = 6.43e2, reference = 6.48e2, relative error = 0.771605 %

### green4

fail
- block `size`, line 0: ours = 6.43e2, reference = 6.48e2, relative error = 0.771605 %

### greencyc1

fail
- block `size`, line 0: ours = 0e0, reference = 9e0, relative error = 100.000000 %
- block `size`, line 0: ours = 1.027e3, reference = 1.2661e4, relative error = 91.888476 %

### greencyc2

fail
- block `size`, line 0: ours = 1.1e1, reference = 2e1, relative error = 45.000000 %
- block `size`, line 0: ours = 3.034e3, reference = 1.6711e4, relative error = 81.844294 %

### hinge

fail
- block `displacements (vx,vy,vz) for set N1 and time 0.1000000E+01`, line 10: ours = -1.809482e-1, reference = 8.992435e0, relative error = 91.737511 %
- block `displacements (vx,vy,vz) for set N1 and time 0.1000000E+01`, line 10: ours = -1.394078e1, reference = -9.999599e0, relative error = 39.413390 %

### hueeber1

fail
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 10: ours = 3.146464e-7, reference = 4.934943e-7, relative error = 14.832954 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 10: ours = -8.210679e-7, reference = -1.205747e-6, relative error = 31.903799 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 11: ours = 2.880535e-7, reference = 4.934943e-7, relative error = 17.038467 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 11: ours = -7.645719e-7, reference = -1.205747e-6, relative error = 36.589359 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 12: ours = 3.078996e-7, reference = 4.870523e-7, relative error = 14.858233 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 12: ours = -7.378777e-7, reference = -1.117456e-6, relative error = 31.480758 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 13: ours = 2.929266e-7, reference = 4.870523e-7, relative error = 16.100036 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 13: ours = -7.416145e-7, reference = -1.117456e-6, relative error = 31.170843 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 14: ours = 2.95494e-7, reference = 4.735279e-7, relative error = 14.765444 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 14: ours = -7.110941e-7, reference = -1.047794e-6, relative error = 27.924589 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 15: ours = 2.899387e-7, reference = 4.735279e-7, relative error = 15.226179 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 15: ours = -7.12433e-7, reference = -1.047794e-6, relative error = 27.813546 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 16: ours = 2.860692e-7, reference = 4.585791e-7, relative error = 14.307305 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 16: ours = -6.881042e-7, reference = -9.885009e-7, relative error = 24.913742 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 17: ours = 2.837306e-7, reference = 4.585791e-7, relative error = 14.501259 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 17: ours = -6.881917e-7, reference = -9.885009e-7, relative error = 24.906485 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 18: ours = 2.775276e-7, reference = 4.431894e-7, relative error = 13.739350 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 18: ours = -6.669204e-7, reference = -9.362658e-7, relative error = 22.338467 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 19: ours = 2.763595e-7, reference = 4.431894e-7, relative error = 13.836228 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 19: ours = -6.679197e-7, reference = -9.362658e-7, relative error = 22.255589 %
- ... 488 further deviations

### hueeber1_mortar

fail
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 10: ours = 2.907915e-7, reference = 4.934934e-7, relative error = 16.811271 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 10: ours = -7.760105e-7, reference = -1.20575e-6, relative error = 35.640846 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 11: ours = 2.907915e-7, reference = 4.934934e-7, relative error = 16.811271 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 11: ours = -7.760105e-7, reference = -1.20575e-6, relative error = 35.640846 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 12: ours = 2.931346e-7, reference = 4.870514e-7, relative error = 16.082671 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 12: ours = -7.40346e-7, reference = -1.117459e-6, relative error = 31.276218 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 13: ours = 2.931346e-7, reference = 4.870514e-7, relative error = 16.082671 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 13: ours = -7.40346e-7, reference = -1.117459e-6, relative error = 31.276218 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 14: ours = 2.884858e-7, reference = 4.73527e-7, relative error = 15.346564 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 14: ours = -7.121011e-7, reference = -1.047798e-6, relative error = 27.841335 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 15: ours = 2.884858e-7, reference = 4.73527e-7, relative error = 15.346564 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 15: ours = -7.121011e-7, reference = -1.047798e-6, relative error = 27.841335 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 16: ours = 2.820106e-7, reference = 4.585782e-7, relative error = 14.643798 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 16: ours = -6.880831e-7, reference = -9.885045e-7, relative error = 24.915729 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 17: ours = 2.820106e-7, reference = 4.585782e-7, relative error = 14.643798 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 17: ours = -6.880831e-7, reference = -9.885045e-7, relative error = 24.915729 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 18: ours = 2.746512e-7, reference = 4.431885e-7, relative error = 13.977798 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 18: ours = -6.672521e-7, reference = -9.362695e-7, relative error = 22.311209 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 19: ours = 2.746512e-7, reference = 4.431885e-7, relative error = 13.977798 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 19: ours = -6.672521e-7, reference = -9.362695e-7, relative error = 22.311209 %
- ... 488 further deviations

### hueeber2

fail
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 10: ours = 3.938473e-7, reference = 1.10364e-6, relative error = 49.435312 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 10: ours = -3.895524e-7, reference = -1.435801e-6, relative error = 72.868636 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 11: ours = 3.95132e-7, reference = 1.10364e-6, relative error = 49.345836 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 11: ours = -3.897884e-7, reference = -1.435801e-6, relative error = 72.852199 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 12: ours = 3.98126e-7, reference = 1.097193e-6, relative error = 48.688293 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 12: ours = -3.561086e-7, reference = -1.335108e-6, relative error = 68.184895 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 13: ours = 3.999237e-7, reference = 1.097193e-6, relative error = 48.563088 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 13: ours = -3.560099e-7, reference = -1.335108e-6, relative error = 68.191769 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 14: ours = 3.946697e-7, reference = 1.083647e-6, relative error = 47.985570 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 14: ours = -3.329602e-7, reference = -1.253051e-6, relative error = 64.082056 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 15: ours = 3.980429e-7, reference = 1.083647e-6, relative error = 47.750635 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 15: ours = -3.322162e-7, reference = -1.253051e-6, relative error = 64.133874 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 16: ours = 3.915003e-7, reference = 1.068662e-6, relative error = 47.162643 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 16: ours = -3.281272e-7, reference = -1.181399e-6, relative error = 59.428277 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 17: ours = 3.937432e-7, reference = 1.068662e-6, relative error = 47.006431 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 17: ours = -3.060353e-7, reference = -1.181399e-6, relative error = 60.966924 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 18: ours = 3.864322e-7, reference = 1.053232e-6, relative error = 46.440962 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 18: ours = -2.975808e-7, reference = -1.11687e-6, relative error = 57.061473 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 19: ours = 3.891463e-7, reference = 1.053232e-6, relative error = 46.251932 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 19: ours = -2.957012e-7, reference = -1.11687e-6, relative error = 57.192383 %
- ... 485 further deviations

### hueeber2_mortar

fail
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 10: ours = 3.910185e-7, reference = 1.103643e-6, relative error = 49.632747 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 10: ours = -3.876493e-7, reference = -1.435795e-6, relative error = 73.001069 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 11: ours = 3.910185e-7, reference = 1.103643e-6, relative error = 49.632747 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 11: ours = -3.876493e-7, reference = -1.435795e-6, relative error = 73.001069 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 12: ours = 3.957409e-7, reference = 1.097196e-6, relative error = 48.854823 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 12: ours = -3.546679e-7, reference = -1.335103e-6, relative error = 68.285173 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 13: ours = 3.957409e-7, reference = 1.097196e-6, relative error = 48.854823 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 13: ours = -3.546679e-7, reference = -1.335103e-6, relative error = 68.285173 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 14: ours = 3.934606e-7, reference = 1.083651e-6, relative error = 48.070261 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 14: ours = -3.308326e-7, reference = -1.253045e-6, relative error = 64.230089 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 15: ours = 3.934606e-7, reference = 1.083651e-6, relative error = 48.070261 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 15: ours = -3.308326e-7, reference = -1.253045e-6, relative error = 64.230089 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 16: ours = 3.895364e-7, reference = 1.068665e-6, relative error = 47.299830 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 16: ours = -3.109609e-7, reference = -1.181393e-6, relative error = 60.623703 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 17: ours = 3.895364e-7, reference = 1.068665e-6, relative error = 47.299830 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 17: ours = -3.109609e-7, reference = -1.181393e-6, relative error = 60.623703 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 18: ours = 3.846809e-7, reference = 1.053236e-6, relative error = 46.563409 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 18: ours = -2.934853e-7, reference = -1.116864e-6, relative error = 57.346536 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 19: ours = 3.846809e-7, reference = 1.053236e-6, relative error = 46.563409 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 19: ours = -2.934853e-7, reference = -1.116864e-6, relative error = 57.346536 %
- ... 468 further deviations

### hueeber3

fail
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 10: ours = 4.622416e-7, reference = 4.967544e-7, relative error = 2.878931 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 10: ours = -1.097979e-6, reference = -1.198806e-6, relative error = 8.410619 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 11: ours = 4.557684e-7, reference = 4.967544e-7, relative error = 3.418902 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 11: ours = -1.083062e-6, reference = -1.198806e-6, relative error = 9.654940 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 12: ours = 4.552409e-7, reference = 4.903123e-7, relative error = 2.925528 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 12: ours = -1.006254e-6, reference = -1.110115e-6, relative error = 8.663704 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 13: ours = 4.509124e-7, reference = 4.903123e-7, relative error = 3.286595 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 13: ours = -1.002503e-6, reference = -1.110115e-6, relative error = 8.976598 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 14: ours = 4.412101e-7, reference = 4.76789e-7, relative error = 2.967861 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 14: ours = -9.397214e-7, reference = -1.040058e-6, relative error = 8.369711 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 15: ours = 4.386368e-7, reference = 4.76789e-7, relative error = 3.182517 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 15: ours = -9.390994e-7, reference = -1.040058e-6, relative error = 8.421596 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 16: ours = 4.263765e-7, reference = 4.618458e-7, relative error = 2.958719 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 16: ours = -8.852472e-7, reference = -9.803731e-7, relative error = 7.935054 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 17: ours = 4.246357e-7, reference = 4.618458e-7, relative error = 3.103930 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 17: ours = -8.859892e-7, reference = -9.803731e-7, relative error = 7.873159 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 18: ours = 4.115213e-7, reference = 4.464691e-7, relative error = 2.915217 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 18: ours = -8.377835e-7, reference = -9.277492e-7, relative error = 7.504609 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 19: ours = 4.104745e-7, reference = 4.464691e-7, relative error = 3.002538 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 19: ours = -8.417227e-7, reference = -9.277492e-7, relative error = 7.176015 %
- ... 468 further deviations

### hueeber3_mortar

fail
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 10: ours = 4.482234e-7, reference = 4.967505e-7, relative error = 4.047922 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 10: ours = -1.075171e-6, reference = -1.198815e-6, relative error = 10.313852 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 11: ours = 4.482234e-7, reference = 4.967505e-7, relative error = 4.047922 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 11: ours = -1.075171e-6, reference = -1.198815e-6, relative error = 10.313852 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 12: ours = 4.431264e-7, reference = 4.903083e-7, relative error = 3.935712 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 12: ours = -9.937682e-7, reference = -1.110124e-6, relative error = 9.705901 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 13: ours = 4.431264e-7, reference = 4.903083e-7, relative error = 3.935712 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 13: ours = -9.937682e-7, reference = -1.110124e-6, relative error = 9.705901 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 14: ours = 4.308763e-7, reference = 4.76785e-7, relative error = 3.829507 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 14: ours = -9.305345e-7, reference = -1.040067e-6, relative error = 9.136731 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 15: ours = 4.308763e-7, reference = 4.76785e-7, relative error = 3.829507 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 15: ours = -9.305345e-7, reference = -1.040067e-6, relative error = 9.136731 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 16: ours = 4.171616e-7, reference = 4.618418e-7, relative error = 3.727030 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 16: ours = -8.77485e-7, reference = -9.803832e-7, relative error = 8.583326 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 17: ours = 4.171616e-7, reference = 4.618418e-7, relative error = 3.727030 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 17: ours = -8.77485e-7, reference = -9.803832e-7, relative error = 8.583326 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 18: ours = 4.030066e-7, reference = 4.464651e-7, relative error = 3.625121 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 18: ours = -8.313111e-7, reference = -9.277598e-7, relative error = 8.045336 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 19: ours = 4.030066e-7, reference = 4.464651e-7, relative error = 3.625121 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 19: ours = -8.313111e-7, reference = -9.277598e-7, relative error = 8.045336 %
- ... 476 further deviations

### hueeber4

fail
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 10: ours = 1.202355e-6, reference = 1.351624e-6, relative error = 9.695695 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 10: ours = -1.257414e-6, reference = -1.539539e-6, relative error = 18.325291 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 11: ours = 1.204668e-6, reference = 1.351624e-6, relative error = 9.545455 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 11: ours = -1.256685e-6, reference = -1.539539e-6, relative error = 18.372643 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 12: ours = 1.198564e-6, reference = 1.345174e-6, relative error = 9.522981 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 12: ours = -1.168565e-6, reference = -1.43355e-6, relative error = 17.211971 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 13: ours = 1.201354e-6, reference = 1.345174e-6, relative error = 9.341758 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 13: ours = -1.165042e-6, reference = -1.43355e-6, relative error = 17.440805 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 14: ours = 1.1875e-6, reference = 1.331615e-6, relative error = 9.360919 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 14: ours = -1.097524e-6, reference = -1.346197e-6, relative error = 16.152433 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 15: ours = 1.191129e-6, reference = 1.331615e-6, relative error = 9.125199 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 15: ours = -1.087486e-6, reference = -1.346197e-6, relative error = 16.804446 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 16: ours = 1.176003e-6, reference = 1.316604e-6, relative error = 9.132669 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 16: ours = -1.03965e-6, reference = -1.269273e-6, relative error = 14.915049 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 17: ours = 1.177762e-6, reference = 1.316604e-6, relative error = 9.018414 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 17: ours = -1.012974e-6, reference = -1.269273e-6, relative error = 16.647776 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 18: ours = 1.164263e-6, reference = 1.301146e-6, relative error = 8.891168 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 18: ours = -9.779053e-7, reference = -1.199513e-6, relative error = 14.394419 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 19: ours = 1.163208e-6, reference = 1.301146e-6, relative error = 8.959695 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 19: ours = -9.580526e-7, reference = -1.199513e-6, relative error = 15.683942 %
- ... 507 further deviations

### hueeber4_mortar

fail
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 10: ours = 1.010031e-6, reference = 1.351549e-6, relative error = 22.183725 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 10: ours = -1.054882e-6, reference = -1.539498e-6, relative error = 31.478833 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 11: ours = 1.010031e-6, reference = 1.351549e-6, relative error = 22.183725 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 11: ours = -1.054882e-6, reference = -1.539498e-6, relative error = 31.478833 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 12: ours = 1.006343e-6, reference = 1.345099e-6, relative error = 22.004316 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 12: ours = -9.651196e-7, reference = -1.43351e-6, relative error = 30.424879 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 13: ours = 1.006343e-6, reference = 1.345099e-6, relative error = 22.004316 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 13: ours = -9.651196e-7, reference = -1.43351e-6, relative error = 30.424879 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 14: ours = 9.954762e-7, reference = 1.33154e-6, relative error = 21.829441 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 14: ours = -8.947728e-7, reference = -1.346159e-6, relative error = 29.320350 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 15: ours = 9.954762e-7, reference = 1.33154e-6, relative error = 21.829441 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 15: ours = -8.947728e-7, reference = -1.346159e-6, relative error = 29.320350 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 16: ours = 9.83237e-7, reference = 1.316529e-6, relative error = 21.649395 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 16: ours = -8.344705e-7, reference = -1.269236e-6, relative error = 28.240732 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 17: ours = 9.83237e-7, reference = 1.316529e-6, relative error = 21.649395 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 17: ours = -8.344705e-7, reference = -1.269236e-6, relative error = 28.240732 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 18: ours = 9.70512e-7, reference = 1.301071e-6, relative error = 21.471869 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 18: ours = -7.806918e-7, reference = -1.199478e-6, relative error = 27.202776 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 19: ours = 9.70512e-7, reference = 1.301071e-6, relative error = 21.471869 %
- block `displacements (vx,vy,vz) for set NOUT and time 0.1000000E+01`, line 19: ours = -7.806918e-7, reference = -1.199478e-6, relative error = 27.202776 %
- ... 502 further deviations

### inistrain2

fail
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 10: ours = 0e0, reference = 3.052324e2, relative error = 12.665681 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 10: ours = 0e0, reference = -4.806505e2, relative error = 19.944691 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 10: ours = 0e0, reference = -4.203831e2, relative error = 17.443883 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 10: ours = 0e0, reference = -2.655218e2, relative error = 11.017882 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 10: ours = 0e0, reference = 1.570429e2, relative error = 6.516527 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 10: ours = 0e0, reference = -7.671105e2, relative error = 31.831407 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 11: ours = 0e0, reference = -3.052324e2, relative error = 12.665681 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 11: ours = 0e0, reference = 1.330349e2, relative error = 5.520310 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 11: ours = 0e0, reference = 2.436901e2, relative error = 10.111971 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 11: ours = 0e0, reference = -1.285634e2, relative error = 5.334765 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 11: ours = 0e0, reference = -2.366169e2, relative error = 9.818467 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 11: ours = 0e0, reference = 4.724482e1, relative error = 1.960433 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 12: ours = 0e0, reference = -3.052324e2, relative error = 12.665681 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 12: ours = 0e0, reference = 2.410437e2, relative error = 10.002158 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 12: ours = 0e0, reference = 4.857881e1, relative error = 2.015788 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 12: ours = 0e0, reference = 2.546236e2, relative error = 10.565658 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 12: ours = 0e0, reference = 2.370422e2, relative error = 9.836115 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 12: ours = 0e0, reference = -7.978482e0, relative error = 0.331069 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 13: ours = 0e0, reference = 3.052324e2, relative error = 12.665681 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 13: ours = 0e0, reference = 1.1455e2, relative error = 4.753276 %
- ... 28 further deviations

### interface1

error: ccx-rs exited with exit status: 1: ccx-rs: warning: expanded-solid solve failed (singular system: zero or negative pivot at reduced dof 82); falling back to the equivalent-element path
ccx-rs: error: solution failed: singular system: zero or negative pivot at reduced dof 36

### largerot7

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: nonlinear increment 1/1 did not converge in 50 iterations (residual 2.2370442376085724e37)

### leifer2

fail
- block `STRESS`, line 1940: ours = 2.03263e1, reference = 2.67278e1, relative error = 23.950718 %
- block `STRESS`, line 1940: ours = 9.19272e-1, reference = 3.43346e-1, relative error = 2.154783 %
- block `STRESS`, line 1940: ours = -2.02171e0, reference = -4.83342e0, relative error = 10.519796 %
- block `STRESS`, line 1943: ours = 9.22695e0, reference = 1.29902e1, relative error = 14.079909 %
- block `STRESS`, line 1943: ours = 4.10163e-1, reference = 2.18083e-1, relative error = 0.718652 %
- block `STRESS`, line 1943: ours = -1.61859e0, reference = -7.39823e-1, relative error = 3.287839 %
- block `STRESS`, line 1946: ours = 7.18941e0, reference = 7.69917e0, relative error = 1.907228 %
- block `STRESS`, line 1946: ours = 1.64752e0, reference = 1.93082e0, relative error = 1.059945 %
- block `STRESS`, line 1946: ours = -3.99484e0, reference = -4.69898e0, relative error = 2.634485 %
- block `STRESS`, line 1949: ours = 1.07119e1, reference = 6.34177e0, relative error = 16.350504 %
- block `STRESS`, line 1949: ours = 1.6298e0, reference = 2.72284e0, relative error = 4.089525 %
- block `STRESS`, line 1949: ours = -5.18818e0, reference = -5.1501e0, relative error = 0.142473 %
- block `STRESS`, line 1952: ours = 2.67283e1, reference = 2.03261e1, relative error = 23.953337 %
- block `STRESS`, line 1952: ours = 3.43495e-1, reference = 9.19309e-1, relative error = 2.154364 %
- block `STRESS`, line 1952: ours = -4.83416e0, reference = -2.02142e0, relative error = 10.523650 %
- block `STRESS`, line 1954: ours = 1.05336e1, reference = 9.77108e0, relative error = 2.852910 %
- block `STRESS`, line 1954: ours = 1.31094e0, reference = 8.01749e-1, relative error = 1.905099 %
- block `STRESS`, line 1954: ours = -3.16691e0, reference = -3.24118e0, relative error = 0.277875 %
- block `STRESS`, line 1956: ours = 7.54132e0, reference = 7.17062e0, relative error = 1.386945 %
- block `STRESS`, line 1956: ours = 2.39695e0, reference = 2.23817e0, relative error = 0.594063 %
- ... 581 further deviations

### lin_stat_cooks_beam_128

fail
- block `size`, line 0: ours = 3.2e1, reference = 8.1e2, relative error = 96.049383 %

### lin_stat_initial_temp_condition

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: unsupported nonlinear model for element 1: element type US3 has no total-Lagrangian formulation in the nonlinear driver (supported: C3D*, CPS*, CPE*, CAX*; point elements are linear)

### lin_stat_pres_load

fail
- block `size`, line 0: ours = 3.2e1, reference = 4.314e3, relative error = 99.258229 %

### lin_stat_th_gradient

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: unsupported nonlinear model for element 1: element type US3 has no total-Lagrangian formulation in the nonlinear driver (supported: C3D*, CPS*, CPE*, CAX*; point elements are linear)

### lin_stat_twisted_beam

fail
- block `size`, line 0: ours = 3.2e1, reference = 2.306e3, relative error = 98.612316 %

### mass2

missing reference

### mass3

fail
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 30: ours = 1.060595e0, reference = -1.13274e0, relative error = 1.028463 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 31: ours = 1.060595e0, reference = -1.13274e0, relative error = 1.028463 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 32: ours = 1.273574e-1, reference = -1.652541e-1, relative error = 0.137207 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 32: ours = -1.54467e-1, reference = 1.545186e-1, relative error = 0.144884 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 33: ours = 1.273574e-1, reference = -1.652541e-1, relative error = 0.137207 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 33: ours = 1.54467e-1, reference = -1.545186e-1, relative error = 0.144884 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 40: ours = 1.344972e-1, reference = -1.34554e-1, relative error = 0.126159 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 41: ours = -1.344972e-1, reference = 1.34554e-1, relative error = 0.126159 %

### membrane3

fail
- block `STRESS`, line 205: ours = -1.9694e-2, reference = 1.8821e-3, relative error = 0.327611 %
- block `STRESS`, line 205: ours = 4.976e-2, reference = 1.78072e-1, relative error = 1.948283 %
- block `STRESS`, line 205: ours = 4.976e-2, reference = 1.78072e-1, relative error = 1.948283 %
- block `STRESS`, line 207: ours = 2.29178e-2, reference = -4.51164e-3, relative error = 0.416487 %
- block `STRESS`, line 207: ours = 6.57915e0, reference = 6.5859e0, relative error = 0.102492 %
- block `STRESS`, line 207: ours = 1.05791e-1, reference = -2.24656e-2, relative error = 1.947442 %
- block `STRESS`, line 207: ours = 1.05791e-1, reference = -2.24656e-2, relative error = 1.947442 %
- block `STRESS`, line 208: ours = -1.9694e-2, reference = 1.88209e-3, relative error = 0.327610 %
- block `STRESS`, line 208: ours = 4.976e-2, reference = 1.78072e-1, relative error = 1.948283 %
- block `STRESS`, line 208: ours = -4.976e-2, reference = -1.78072e-1, relative error = 1.948283 %
- block `STRESS`, line 210: ours = 2.29178e-2, reference = -4.51164e-3, relative error = 0.416487 %
- block `STRESS`, line 210: ours = -6.57915e0, reference = -6.5859e0, relative error = 0.102492 %
- block `STRESS`, line 210: ours = 1.05791e-1, reference = -2.24656e-2, relative error = 1.947442 %
- block `STRESS`, line 210: ours = -1.05791e-1, reference = 2.24656e-2, relative error = 1.947442 %
- block `STRESS`, line 211: ours = -1.9694e-2, reference = 1.8821e-3, relative error = 0.327611 %
- block `STRESS`, line 211: ours = -4.976e-2, reference = -1.78072e-1, relative error = 1.948283 %
- block `STRESS`, line 211: ours = -4.976e-2, reference = -1.78072e-1, relative error = 1.948283 %
- block `STRESS`, line 213: ours = 2.29178e-2, reference = -4.51164e-3, relative error = 0.416487 %
- block `STRESS`, line 213: ours = 6.57915e0, reference = 6.5859e0, relative error = 0.102492 %
- block `STRESS`, line 213: ours = -1.05791e-1, reference = 2.24656e-2, relative error = 1.947442 %
- ... 260 further deviations

### metalforming

error: ccx-rs exceeded the per-case timeout of 1200 s

### mohr2

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: nonlinear increment 1/48 did not converge in 50 iterations (residual 1.0028306660636588e-6)

### networkmpc2

fail
- block `STTEMP`, line 88: ours = 8.19e2, reference = 7.46337e2, relative error = 9.735950 %
- block `STTEMP`, line 89: ours = 8.19e2, reference = 7.46337e2, relative error = 9.735950 %
- block `STTEMP`, line 90: ours = 8.19e2, reference = 7.45013e2, relative error = 9.913350 %
- block `STTEMP`, line 91: ours = 8.19e2, reference = 7.43689e2, relative error = 10.090750 %
- block `STTEMP`, line 92: ours = 8.19e2, reference = 7.43689e2, relative error = 10.090750 %
- block `STTEMP`, line 93: ours = 8.19e2, reference = 7.43689e2, relative error = 10.090750 %
- block `STTEMP`, line 94: ours = 8.19e2, reference = 7.43689e2, relative error = 10.090750 %
- block `STTEMP`, line 95: ours = 8.19e2, reference = 7.42181e2, relative error = 10.292803 %
- block `STTEMP`, line 96: ours = 8.19e2, reference = 7.40673e2, relative error = 10.494857 %
- block `STTEMP`, line 97: ours = 8.19e2, reference = 7.40673e2, relative error = 10.494857 %

### oneel20fi2

fail
- block `temperatures for set NALL and time 0.1000000E-01`, line 22: ours = 3.782139e0, reference = 3.876255e0, relative error = 1.882320 %
- block `temperatures for set NALL and time 0.1000000E-01`, line 23: ours = 3.782139e0, reference = 3.876255e0, relative error = 1.882320 %
- block `temperatures for set NALL and time 0.1000000E-01`, line 24: ours = 3.782139e0, reference = 3.876255e0, relative error = 1.882320 %
- block `temperatures for set NALL and time 0.1000000E-01`, line 25: ours = 3.782139e0, reference = 3.876255e0, relative error = 1.882320 %
- block `temperatures for set NALL and time 0.2000000E-01`, line 48: ours = 3.025989e0, reference = 3.005032e0, relative error = 0.419140 %
- block `temperatures for set NALL and time 0.2000000E-01`, line 49: ours = 3.025989e0, reference = 3.005032e0, relative error = 0.419140 %
- block `temperatures for set NALL and time 0.2000000E-01`, line 50: ours = 3.025989e0, reference = 3.005032e0, relative error = 0.419140 %
- block `temperatures for set NALL and time 0.2000000E-01`, line 51: ours = 3.025989e0, reference = 3.005032e0, relative error = 0.419140 %
- block `temperatures for set NALL and time 0.3500000E-01`, line 74: ours = 2.666531e0, reference = 2.640652e0, relative error = 0.517580 %
- block `temperatures for set NALL and time 0.3500000E-01`, line 75: ours = 2.666531e0, reference = 2.640652e0, relative error = 0.517580 %
- block `temperatures for set NALL and time 0.3500000E-01`, line 76: ours = 2.666531e0, reference = 2.640652e0, relative error = 0.517580 %
- block `temperatures for set NALL and time 0.3500000E-01`, line 77: ours = 2.666531e0, reference = 2.640652e0, relative error = 0.517580 %
- block `temperatures for set NALL and time 0.5750000E-01`, line 100: ours = 2.539078e0, reference = 2.528558e0, relative error = 0.210400 %
- block `temperatures for set NALL and time 0.5750000E-01`, line 101: ours = 2.539078e0, reference = 2.528558e0, relative error = 0.210400 %
- block `temperatures for set NALL and time 0.5750000E-01`, line 102: ours = 2.539078e0, reference = 2.528558e0, relative error = 0.210400 %
- block `temperatures for set NALL and time 0.5750000E-01`, line 103: ours = 2.539078e0, reference = 2.528558e0, relative error = 0.210400 %

### oneel20fi3

fail
- block `temperatures for set NALL and time 0.2178125E+00`, line 172: ours = 4.990254e0, reference = 4.996297e0, relative error = 0.120860 %
- block `temperatures for set NALL and time 0.2178125E+00`, line 173: ours = 4.990254e0, reference = 4.996297e0, relative error = 0.120860 %
- block `temperatures for set NALL and time 0.2178125E+00`, line 174: ours = 4.990254e0, reference = 4.996297e0, relative error = 0.120860 %
- block `temperatures for set NALL and time 0.2178125E+00`, line 175: ours = 4.990254e0, reference = 4.996297e0, relative error = 0.120860 %
- block `temperatures for set NALL and time 0.2178125E+00`, line 180: ours = 4.990254e0, reference = 4.996297e0, relative error = 0.120860 %
- block `temperatures for set NALL and time 0.2178125E+00`, line 181: ours = 4.990254e0, reference = 4.996297e0, relative error = 0.120860 %
- block `temperatures for set NALL and time 0.2178125E+00`, line 182: ours = 4.990254e0, reference = 4.996297e0, relative error = 0.120860 %
- block `temperatures for set NALL and time 0.2178125E+00`, line 183: ours = 4.990254e0, reference = 4.996297e0, relative error = 0.120860 %
- block `temperatures for set NALL and time 0.2178125E+00`, line 192: ours = 4.990254e0, reference = 4.996297e0, relative error = 0.120860 %
- block `temperatures for set NALL and time 0.3317188E+00`, line 199: ours = 4.984618e0, reference = 4.994361e0, relative error = 0.194860 %
- block `temperatures for set NALL and time 0.3317188E+00`, line 200: ours = 4.984618e0, reference = 4.994361e0, relative error = 0.194860 %
- block `temperatures for set NALL and time 0.3317188E+00`, line 201: ours = 4.984618e0, reference = 4.994361e0, relative error = 0.194860 %
- block `temperatures for set NALL and time 0.3317188E+00`, line 202: ours = 4.984618e0, reference = 4.994361e0, relative error = 0.194860 %
- block `temperatures for set NALL and time 0.3317188E+00`, line 207: ours = 4.984618e0, reference = 4.994361e0, relative error = 0.194860 %
- block `temperatures for set NALL and time 0.3317188E+00`, line 208: ours = 4.984618e0, reference = 4.994361e0, relative error = 0.194860 %
- block `temperatures for set NALL and time 0.3317188E+00`, line 209: ours = 4.984618e0, reference = 4.994361e0, relative error = 0.194860 %
- block `temperatures for set NALL and time 0.3317188E+00`, line 210: ours = 4.984618e0, reference = 4.994361e0, relative error = 0.194860 %
- block `temperatures for set NALL and time 0.3317188E+00`, line 219: ours = 4.984618e0, reference = 4.994361e0, relative error = 0.194860 %
- block `temperatures for set NALL and time 0.5025781E+00`, line 226: ours = 4.976082e0, reference = 4.991456e0, relative error = 0.307480 %
- block `temperatures for set NALL and time 0.5025781E+00`, line 227: ours = 4.976082e0, reference = 4.991456e0, relative error = 0.307480 %
- ... 245 further deviations

### oneel20rs

fail
- block `size`, line 0: ours = 6.3e1, reference = 1.23e2, relative error = 48.780488 %

### oneeltruss

fail
- block `STRESS`, line 113: ours = -7.1445e-1, reference = 4.21366e-1, relative error = 3.212704 %
- block `STRESS`, line 113: ours = -7.69963e-1, reference = 1.88027e0, relative error = 7.496296 %
- block `STRESS`, line 113: ours = -4.45324e-1, reference = 6.90492e-1, relative error = 3.212704 %
- block `STRESS`, line 113: ours = -5.8703e-15, reference = -9.91674e-1, relative error = 2.804992 %
- block `STRESS`, line 116: ours = 1.29155e0, reference = 4.21366e-1, relative error = 2.461352 %
- block `STRESS`, line 116: ours = 3.21017e0, reference = 1.88027e0, relative error = 3.761678 %
- block `STRESS`, line 116: ours = 1.35052e0, reference = 6.90492e-1, relative error = 1.866917 %
- block `STRESS`, line 116: ours = 7.32899e-1, reference = 9.91674e-1, relative error = 0.731956 %
- block `STRESS`, line 119: ours = -5.18026e0, reference = -4.04444e0, relative error = 3.212715 %
- block `STRESS`, line 119: ours = -7.69963e-1, reference = 1.88027e0, relative error = 7.496296 %
- block `STRESS`, line 119: ours = -1.78507e0, reference = -6.49251e-1, relative error = 3.212712 %
- block `STRESS`, line 119: ours = -1.0103e-14, reference = 4.74124e-1, relative error = 1.341080 %
- block `STRESS`, line 126: ours = 1.29155e0, reference = -4.04444e0, relative error = 15.093073 %
- block `STRESS`, line 126: ours = 3.21017e0, reference = 1.88027e0, relative error = 3.761678 %
- block `STRESS`, line 126: ours = 1.35052e0, reference = -6.49251e-1, relative error = 5.656437 %
- block `STRESS`, line 126: ours = -7.32899e-1, reference = -4.74124e-1, relative error = 0.731956 %
- block `STRESS`, line 133: ours = 4.21366e-1, reference = -7.1445e-1, relative error = 3.212704 %
- block `STRESS`, line 133: ours = 1.88027e0, reference = -7.69963e-1, relative error = 7.496296 %
- block `STRESS`, line 133: ours = 6.90492e-1, reference = -4.45324e-1, relative error = 3.212704 %
- block `STRESS`, line 135: ours = 4.21366e-1, reference = 1.29155e0, relative error = 2.461352 %
- ... 10 further deviations

### opt1

fail
- block `size`, line 0: ours = 1.2e1, reference = 3.6e1, relative error = 66.666667 %
- block `size`, line 0: ours = 2.52e3, reference = 2.25e3, relative error = 12.000000 %

### opt1dp

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: element error: material 'HY' has no *ELASTIC definition

### opt2

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: cyclic multi-point constraints involving dof 25

### opt3

fail
- block `size`, line 0: ours = 1.2e1, reference = 3.6e1, relative error = 66.666667 %
- block `size`, line 0: ours = 2.52e3, reference = 2.25e3, relative error = 12.000000 %

### pipe2

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: fluid: mixed network Newton did not converge in 0 iterations (residual inf)

### planestress3dsens

fail
- block `STRAINENERGY 0.2380952E-03 0.1190482E-03 ENER_OBJ`, line 11: ours = 5.952381e-5, reference = 1.190482e-4, relative error = 25.000248 %

### planestress4

fail
- block `STRESS`, line 148: ours = 4.66354e1, reference = 8.44008e1, relative error = 21.585039 %
- block `STRESS`, line 148: ours = 1.14327e1, reference = 1.71867e1, relative error = 3.288733 %
- block `STRESS`, line 148: ours = 1.6596e1, reference = 2.24639e1, relative error = 3.353833 %
- block `STRESS`, line 151: ours = 2.67807e0, reference = 2.13539e1, relative error = 10.674282 %
- block `STRESS`, line 151: ours = -7.0656e0, reference = 9.64883e0, relative error = 9.553232 %
- block `STRESS`, line 151: ours = -4.98937e0, reference = 1.85516e1, relative error = 13.454981 %
- block `STRESS`, line 154: ours = 5.62863e1, reference = 3.83476e1, relative error = 10.252971 %
- block `STRESS`, line 154: ours = -2.19502e0, reference = -2.8101e1, relative error = 14.806717 %
- block `STRESS`, line 154: ours = -1.19761e1, reference = -1.46854e-7, relative error = 6.845011 %
- block `STRESS`, line 157: ours = 7.21335e1, reference = 7.92308e1, relative error = 4.056504 %
- block `STRESS`, line 157: ours = 5.58413e0, reference = 1.56323e1, relative error = 5.743091 %
- block `STRESS`, line 157: ours = 8.13495e0, reference = -8.04684e-8, relative error = 4.649579 %
- block `STRESS`, line 160: ours = 8.44008e1, reference = 4.66354e1, relative error = 21.585039 %
- block `STRESS`, line 160: ours = 1.71867e1, reference = 1.14327e1, relative error = 3.288733 %
- block `STRESS`, line 160: ours = 2.24639e1, reference = 1.6596e1, relative error = 3.353833 %
- block `STRESS`, line 160: ours = -7.17959e-14, reference = 2.00621e-1, relative error = 0.114666 %
- block `STRESS`, line 162: ours = 1.99468e1, reference = 2.98508e1, relative error = 5.660690 %
- block `STRESS`, line 162: ours = -1.22042e1, reference = -9.22608e0, relative error = 1.702162 %
- block `STRESS`, line 162: ours = -3.80909e0, reference = 2.17025e0, relative error = 3.417527 %
- block `STRESS`, line 164: ours = -4.90654e0, reference = -1.44003e-7, relative error = 2.804362 %
- ... 50 further deviations

### plate

fail
- block `size`, line 0: ours = 5.28e2, reference = 4.4e1, relative error = 1100.000000 %

### poi2dturb

fail
- block `V3DF`, line 495: ours = -1.5512e-3, reference = 1.99795e-4, relative error = 0.112423 %
- block `V3DF`, line 497: ours = -1.5512e-3, reference = 1.99795e-4, relative error = 0.112423 %
- block `V3DF`, line 499: ours = 8.40101e-3, reference = -6.73602e-4, relative error = 0.582640 %
- block `V3DF`, line 501: ours = 8.40101e-3, reference = -6.73602e-4, relative error = 0.582640 %
- block `V3DF`, line 503: ours = 5.42241e-1, reference = 5.43938e-1, relative error = 0.108957 %
- block `V3DF`, line 503: ours = 8.40101e-3, reference = 3.49575e-3, relative error = 0.314944 %
- block `V3DF`, line 505: ours = 5.42241e-1, reference = 5.43938e-1, relative error = 0.108957 %
- block `V3DF`, line 505: ours = 8.40101e-3, reference = 3.49575e-3, relative error = 0.314944 %
- block `V3DF`, line 525: ours = 7.58772e-3, reference = -4.59172e-4, relative error = 0.516654 %
- block `V3DF`, line 526: ours = 7.58772e-3, reference = -4.59172e-4, relative error = 0.516654 %
- block `V3DF`, line 527: ours = 7.58772e-3, reference = 2.5648e-3, relative error = 0.322499 %
- block `V3DF`, line 528: ours = 7.58772e-3, reference = 2.5648e-3, relative error = 0.322499 %
- block `V3DF`, line 547: ours = 4.75933e-3, reference = -3.38954e-4, relative error = 0.327338 %
- block `V3DF`, line 548: ours = 4.75933e-3, reference = -3.38954e-4, relative error = 0.327338 %
- block `V3DF`, line 549: ours = 1.27104e0, reference = 1.26946e0, relative error = 0.101445 %
- block `V3DF`, line 549: ours = 4.75933e-3, reference = 1.68011e-3, relative error = 0.197703 %
- block `V3DF`, line 550: ours = 1.27104e0, reference = 1.26946e0, relative error = 0.101445 %
- block `V3DF`, line 550: ours = 4.75933e-3, reference = 1.68011e-3, relative error = 0.197703 %
- block `V3DF`, line 569: ours = 2.28116e-3, reference = -1.69043e-4, relative error = 0.157316 %
- block `V3DF`, line 570: ours = 2.28116e-3, reference = -1.69043e-4, relative error = 0.157316 %
- ... 180 further deviations

### pret1

fail
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 18: ours = -1.261692e2, reference = -1.260307e2, relative error = 0.109894 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 20: ours = -1.261692e2, reference = -1.260307e2, relative error = 0.109894 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 22: ours = -1.261692e2, reference = -1.260307e2, relative error = 0.109894 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 24: ours = -1.261692e2, reference = -1.260307e2, relative error = 0.109894 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 35: ours = 4.699785e1, reference = 4.684049e1, relative error = 0.124858 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 37: ours = 4.699785e1, reference = 4.684049e1, relative error = 0.124858 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 47: ours = 4.699785e1, reference = 4.684049e1, relative error = 0.124858 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 49: ours = 4.699785e1, reference = 4.684049e1, relative error = 0.124858 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 82: ours = 4.699785e1, reference = 4.684049e1, relative error = 0.124858 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 84: ours = 4.699785e1, reference = 4.684049e1, relative error = 0.124858 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 94: ours = 4.699785e1, reference = 4.684049e1, relative error = 0.124858 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 96: ours = 4.699785e1, reference = 4.684049e1, relative error = 0.124858 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 107: ours = -1.261692e2, reference = -1.260307e2, relative error = 0.109894 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 109: ours = -1.261692e2, reference = -1.260307e2, relative error = 0.109894 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 111: ours = -1.261692e2, reference = -1.260307e2, relative error = 0.109894 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 113: ours = -1.261692e2, reference = -1.260307e2, relative error = 0.109894 %

### pret2

error: ccx-rs exited with exit status: 1: ccx-rs: warning: pure axisymmetric model: the exact CAX element is used instead of the fixed 2-degree sector expansion: using the equivalent-element path instead of the expanded-solid formulation
ccx-rs: error: solution failed: invalid multi-point constraint: *PRE-TENSION SECTION: cannot determine the surface normal

### pret4

fail
- block `forces (fx,fy,fz) for set NALL and time 0.1000000E+01`, line 170: ours = 0e0, reference = -1e1, relative error = 100.000000 %
- block `DISP`, line 237: ours = -1.15029e-3, reference = -1.15615e-3, relative error = 0.352238 %
- block `DISP`, line 237: ours = 4.78063e-4, reference = 4.83101e-4, relative error = 0.302828 %
- block `DISP`, line 240: ours = -1.15029e-3, reference = -1.15615e-3, relative error = 0.352238 %
- block `DISP`, line 240: ours = -5.28342e-4, reference = -5.33474e-4, relative error = 0.308478 %
- block `DISP`, line 245: ours = -4.47362e-4, reference = -4.49519e-4, relative error = 0.129655 %
- block `DISP`, line 248: ours = -4.47362e-4, reference = -4.49519e-4, relative error = 0.129655 %
- block `DISP`, line 249: ours = -3.9085e-4, reference = -3.92962e-4, relative error = 0.126950 %
- block `DISP`, line 251: ours = -3.9085e-4, reference = -3.92962e-4, relative error = 0.126950 %
- block `DISP`, line 251: ours = -2.13372e-4, reference = -2.15052e-4, relative error = 0.100983 %
- block `DISP`, line 265: ours = 1.15029e-3, reference = 1.15615e-3, relative error = 0.352238 %
- block `DISP`, line 265: ours = 4.78063e-4, reference = 4.83101e-4, relative error = 0.302828 %
- block `DISP`, line 268: ours = 1.15029e-3, reference = 1.15615e-3, relative error = 0.352238 %
- block `DISP`, line 268: ours = -5.28342e-4, reference = -5.33474e-4, relative error = 0.308478 %
- block `DISP`, line 269: ours = 3.9085e-4, reference = 3.92962e-4, relative error = 0.126950 %
- block `DISP`, line 271: ours = 3.9085e-4, reference = 3.92962e-4, relative error = 0.126950 %
- block `DISP`, line 271: ours = -2.13372e-4, reference = -2.15052e-4, relative error = 0.100983 %
- block `DISP`, line 273: ours = 4.47362e-4, reference = 4.49519e-4, relative error = 0.129655 %
- block `DISP`, line 276: ours = 4.47362e-4, reference = 4.49519e-4, relative error = 0.129655 %
- block `DISP`, line 279: ours = -2.98775e-4, reference = -3.00568e-4, relative error = 0.107775 %
- ... 49 further deviations

### pret5

error: ccx-rs exited with exit status: 1: ccx-rs: warning: *PRE-TENSION SECTION on a 1-D/2-D model: using the equivalent-element path instead of the expanded-solid formulation
ccx-rs: error: solution failed: singular system: zero or negative pivot at reduced dof 2

### pret6

error: ccx-rs exited with exit status: 1: ccx-rs: warning: *PRE-TENSION SECTION on a 1-D/2-D model: using the equivalent-element path instead of the expanded-solid formulation
ccx-rs: error: solution failed: singular system: zero or negative pivot at reduced dof 2

### pret7

error: ccx-rs exited with exit status: 1: ccx-rs: warning: *PRE-TENSION SECTION on a 1-D/2-D model: using the equivalent-element path instead of the expanded-solid formulation
ccx-rs: error: solution failed: invalid multi-point constraint: *PRE-TENSION SECTION: cannot determine the surface normal

### punch1

fail
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 10: ours = 3.844448e-5, reference = 3.706028e-5, relative error = 0.212065 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 10: ours = -1.266702e-4, reference = -1.254755e-4, relative error = 0.183033 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 10: ours = -1.070948e-4, reference = -1.062273e-4, relative error = 0.132905 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 11: ours = -5.685409e-6, reference = -6.4588e-6, relative error = 0.118487 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 11: ours = -1.00212e-4, reference = -1.014949e-4, relative error = 0.196546 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 12: ours = -4.961976e-5, reference = -5.039442e-5, relative error = 0.118681 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = 6.679815e-5, reference = 6.486773e-5, relative error = 0.295748 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = -1.289993e-4, reference = -1.3074e-4, relative error = 0.266683 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = -2.29049e-4, reference = -2.280238e-4, relative error = 0.157065 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 15: ours = -5.667441e-5, reference = -5.598935e-5, relative error = 0.104954 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 15: ours = -1.574095e-4, reference = -1.559627e-4, relative error = 0.221656 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 17: ours = 4.552067e-5, reference = 4.345177e-5, relative error = 0.316964 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 17: ours = -1.463877e-4, reference = -1.451925e-4, relative error = 0.183110 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 17: ours = -1.236384e-4, reference = -1.33801e-4, relative error = 1.556953 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 18: ours = 1.449459e-5, reference = 1.382795e-5, relative error = 0.102132 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 18: ours = -1.126928e-4, reference = -1.120135e-4, relative error = 0.104072 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 20: ours = 1.13957e-5, reference = 1.037867e-5, relative error = 0.155813 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 20: ours = -5.12874e-5, reference = -5.227061e-5, relative error = 0.150632 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 21: ours = 3.641514e-5, reference = 3.54064e-5, relative error = 0.154543 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 21: ours = -6.866406e-5, reference = -7.059454e-5, relative error = 0.295758 %
- ... 612 further deviations

### punch2

fail
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 10: ours = 3.844448e-5, reference = 3.706028e-5, relative error = 0.212065 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 10: ours = -1.266702e-4, reference = -1.254755e-4, relative error = 0.183033 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 10: ours = -1.070948e-4, reference = -1.062273e-4, relative error = 0.132905 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 11: ours = -5.685409e-6, reference = -6.4588e-6, relative error = 0.118487 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 11: ours = -1.00212e-4, reference = -1.014949e-4, relative error = 0.196546 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 12: ours = -4.961976e-5, reference = -5.039442e-5, relative error = 0.118681 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = 6.679815e-5, reference = 6.486773e-5, relative error = 0.295748 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = -1.289993e-4, reference = -1.3074e-4, relative error = 0.266683 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = -2.29049e-4, reference = -2.280238e-4, relative error = 0.157065 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 15: ours = -5.667441e-5, reference = -5.598935e-5, relative error = 0.104954 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 15: ours = -1.574095e-4, reference = -1.559627e-4, relative error = 0.221656 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 17: ours = 4.552067e-5, reference = 4.345177e-5, relative error = 0.316964 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 17: ours = -1.463877e-4, reference = -1.451925e-4, relative error = 0.183110 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 17: ours = -1.236384e-4, reference = -1.33801e-4, relative error = 1.556953 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 18: ours = 1.449459e-5, reference = 1.382795e-5, relative error = 0.102132 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 18: ours = -1.126928e-4, reference = -1.120135e-4, relative error = 0.104072 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 20: ours = 1.13957e-5, reference = 1.037867e-5, relative error = 0.155813 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 20: ours = -5.12874e-5, reference = -5.227061e-5, relative error = 0.150632 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 21: ours = 3.641514e-5, reference = 3.54064e-5, relative error = 0.154543 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 21: ours = -6.866406e-5, reference = -7.059454e-5, relative error = 0.295758 %
- ... 612 further deviations

### ring1

fail
- block `size`, line 0: ours = 3.6e1, reference = 8.2e1, relative error = 56.097561 %

### ring2

fail
- block `size`, line 0: ours = 3.6e1, reference = 8.2e1, relative error = 56.097561 %

### ringfcontact5

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: conflicting multi-point constraints for dof 1047

### rot1

fail
- block `displacements (vx,vy,vz) for set NS_ALL and time 0.1000000E+01`, line 11: ours = 9.029549e-3, reference = 1.045381e-2, relative error = 0.830960 %
- block `displacements (vx,vy,vz) for set NS_ALL and time 0.1000000E+01`, line 12: ours = 3.611819e-2, reference = 4.18656e-2, relative error = 3.353224 %
- block `displacements (vx,vy,vz) for set NS_ALL and time 0.1000000E+01`, line 13: ours = 8.274782e-2, reference = 9.521026e-2, relative error = 7.270990 %
- block `displacements (vx,vy,vz) for set NS_ALL and time 0.1000000E+01`, line 14: ours = 1.504669e-1, reference = 1.713995e-1, relative error = 12.212754 %
- block `displacements (vx,vy,vz) for set NS_ALL and time 0.2000000E+01`, line 24: ours = 7.128911e-30, reference = 2.250464e-4, relative error = 0.531121 %
- block `displacements (vx,vy,vz) for set NS_ALL and time 0.2000000E+01`, line 25: ours = 3.569085e-30, reference = 5.747208e-5, relative error = 0.135637 %
- block `displacements (vx,vy,vz) for set NS_ALL and time 0.2000000E+01`, line 27: ours = 1.051143e-2, reference = 1.057745e-2, relative error = 0.155811 %
- block `displacements (vx,vy,vz) for set NS_ALL and time 0.2000000E+01`, line 28: ours = 4.211236e-2, reference = 4.237195e-2, relative error = 0.612646 %

### rot2

fail
- block `displacements (vx,vy,vz) for set NS_ALL and time 0.1000000E+01`, line 12: ours = 4.142996e-2, reference = 4.18656e-2, relative error = 0.254166 %
- block `displacements (vx,vy,vz) for set NS_ALL and time 0.1000000E+01`, line 13: ours = 9.432118e-2, reference = 9.521026e-2, relative error = 0.518718 %
- block `displacements (vx,vy,vz) for set NS_ALL and time 0.1000000E+01`, line 14: ours = 1.700004e-1, reference = 1.713995e-1, relative error = 0.816280 %
- block `displacements (vx,vy,vz) for set NS_ALL and time 0.2000000E+01`, line 26: ours = 2.028346e-3, reference = 2.120797e-3, relative error = 0.185182 %
- block `displacements (vx,vy,vz) for set NS_ALL and time 0.2000000E+01`, line 27: ours = 1.4946e-2, reference = 1.513468e-2, relative error = 0.377932 %
- block `displacements (vx,vy,vz) for set NS_ALL and time 0.2000000E+01`, line 28: ours = 4.962739e-2, reference = 4.992431e-2, relative error = 0.594740 %

### rot3

fail
- block `displacements (vx,vy,vz) for set NS_ALL and time 0.1000000E+01`, line 11: ours = 6.579604e-3, reference = 7.209575e-3, relative error = 0.544900 %
- block `displacements (vx,vy,vz) for set NS_ALL and time 0.1000000E+01`, line 12: ours = -1.151382e-3, reference = -1.383826e-3, relative error = 0.201055 %
- block `displacements (vx,vy,vz) for set NS_ALL and time 0.1000000E+01`, line 12: ours = 2.624996e-2, reference = 2.878067e-2, relative error = 2.188964 %
- block `displacements (vx,vy,vz) for set NS_ALL and time 0.1000000E+01`, line 13: ours = -3.881014e-3, reference = -4.725069e-3, relative error = 0.730074 %
- block `displacements (vx,vy,vz) for set NS_ALL and time 0.1000000E+01`, line 13: ours = 5.895978e-2, reference = 6.492439e-2, relative error = 5.159153 %
- block `displacements (vx,vy,vz) for set NS_ALL and time 0.1000000E+01`, line 14: ours = -9.178805e-3, reference = -1.130234e-2, relative error = 1.836774 %
- block `displacements (vx,vy,vz) for set NS_ALL and time 0.1000000E+01`, line 14: ours = 1.045231e-1, reference = 1.156122e-1, relative error = 9.591635 %
- block `displacements (vx,vy,vz) for set NS_ALL and time 0.1000000E+01`, line 14: ours = -5.124246e-16, reference = -1.442734e-4, relative error = 0.124791 %
- block `displacements (vx,vy,vz) for set NS_ALL and time 0.2000000E+01`, line 25: ours = -8.011368e-5, reference = 3.855348e-4, relative error = 1.390900 %
- block `displacements (vx,vy,vz) for set NS_ALL and time 0.2000000E+01`, line 26: ours = -3.203783e-4, reference = 1.557172e-3, relative error = 5.608274 %
- block `displacements (vx,vy,vz) for set NS_ALL and time 0.2000000E+01`, line 27: ours = -1.383003e-4, reference = -2.436339e-4, relative error = 0.314633 %
- block `displacements (vx,vy,vz) for set NS_ALL and time 0.2000000E+01`, line 27: ours = 5.969314e-3, reference = 1.03447e-2, relative error = 13.069351 %
- block `displacements (vx,vy,vz) for set NS_ALL and time 0.2000000E+01`, line 27: ours = -2.176968e-16, reference = -6.614646e-5, relative error = 0.197581 %
- block `displacements (vx,vy,vz) for set NS_ALL and time 0.2000000E+01`, line 28: ours = -1.119724e-3, reference = -1.626901e-3, relative error = 1.514946 %
- block `displacements (vx,vy,vz) for set NS_ALL and time 0.2000000E+01`, line 28: ours = 2.540152e-2, reference = 3.347822e-2, relative error = 24.125237 %
- block `displacements (vx,vy,vz) for set NS_ALL and time 0.2000000E+01`, line 28: ours = -4.744329e-16, reference = -1.352909e-4, relative error = 0.404116 %

### rot4

fail
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 11: ours = -2.761889e-2, reference = -3.206231e-2, relative error = 2.727678 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 12: ours = -3.813314e-2, reference = -3.953616e-2, relative error = 0.861271 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = -4.770437e-3, reference = -6.092914e-3, relative error = 0.811828 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 15: ours = -3.593025e-2, reference = -3.795675e-2, relative error = 1.244006 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 18: ours = -2.761889e-2, reference = -3.20623e-2, relative error = 2.727672 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 20: ours = -3.593025e-2, reference = -3.795675e-2, relative error = 1.244006 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 21: ours = -4.770437e-3, reference = -6.092914e-3, relative error = 0.811828 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 23: ours = -1.362835e-1, reference = -1.536786e-1, relative error = 10.678313 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 24: ours = -1.491896e-1, reference = -1.629012e-1, relative error = 8.417126 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 25: ours = -7.164034e-2, reference = -8.128493e-2, relative error = 5.920515 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 26: ours = -1.468884e-1, reference = -1.615621e-1, relative error = 9.007730 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 27: ours = -8.429431e-2, reference = -9.060018e-2, relative error = 3.870978 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 28: ours = -1.362835e-1, reference = -1.536786e-1, relative error = 10.678313 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 29: ours = -1.468884e-1, reference = -1.615621e-1, relative error = 9.007730 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 30: ours = -7.164034e-2, reference = -8.128493e-2, relative error = 5.920515 %
- block `forces (fx,fy,fz) for set NALL and time 0.1000000E+01`, line 34: ours = -2.251665e-2, reference = -2.191172e-2, relative error = 2.004180 %
- block `forces (fx,fy,fz) for set NALL and time 0.1000000E+01`, line 37: ours = 2.679112e-2, reference = -1.654339e-2, relative error = 143.570576 %
- block `forces (fx,fy,fz) for set NALL and time 0.1000000E+01`, line 41: ours = 9.12109e-3, reference = 3.018342e-2, relative error = 69.781125 %
- block `forces (fx,fy,fz) for set NALL and time 0.1000000E+01`, line 43: ours = -2.251665e-2, reference = -2.191172e-2, relative error = 2.004180 %
- block `forces (fx,fy,fz) for set NALL and time 0.1000000E+01`, line 46: ours = 9.121085e-3, reference = 3.018341e-2, relative error = 69.781108 %
- ... 404 further deviations

### rotor

missing reference

### rotor2

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: element error: nonlinear iteration failed: singular tangent matrix at iteration 1

### rotor3

missing reference

### sc123

fail
- block `size`, line 0: ours = 8.72e2, reference = 1.109e3, relative error = 21.370604 %
- block `size`, line 0: ours = 6.78e2, reference = 4.548e3, relative error = 85.092348 %

### sc123creep

fail
- block `size`, line 0: ours = 5.9e1, reference = 8.9e1, relative error = 33.707865 %

### scheibe

fail
- block `size`, line 0: ours = 1.1e1, reference = 8.03e2, relative error = 98.630137 %

### scheibe2f2f

fail
- block `DISP`, line 2208: ours = -2.98512e-5, reference = -2.33149e-5, relative error = 1.104370 %
- block `DISP`, line 2208: ours = 3.42299e-6, reference = 3.93242e-10, relative error = 0.578280 %
- block `DISP`, line 2209: ours = -2.9385e-5, reference = -2.33149e-5, relative error = 1.025601 %
- block `DISP`, line 2209: ours = 3.46604e-6, reference = 3.92446e-10, relative error = 0.585554 %
- block `DISP`, line 2210: ours = 8.59361e-7, reference = -7.62499e-7, relative error = 0.274029 %
- block `DISP`, line 2211: ours = -2.42903e-5, reference = -2.33025e-5, relative error = 0.166898 %
- block `DISP`, line 2211: ours = 6.23411e-7, reference = -7.62498e-7, relative error = 0.234162 %
- block `DISP`, line 2214: ours = -4.19089e-7, reference = -1.52454e-6, relative error = 0.186776 %
- block `DISP`, line 2215: ours = -8.04302e-7, reference = -1.52454e-6, relative error = 0.121691 %
- block `DISP`, line 2218: ours = -1.31267e-6, reference = -2.28495e-6, relative error = 0.164276 %
- block `DISP`, line 2222: ours = -2.10678e-6, reference = -3.04291e-6, relative error = 0.158168 %
- block `DISP`, line 2226: ours = -2.22668e-5, reference = -2.30038e-5, relative error = 0.124523 %
- block `DISP`, line 2226: ours = -2.9038e-6, reference = -3.7976e-6, relative error = 0.151016 %
- block `DISP`, line 2230: ours = -2.19319e-5, reference = -2.28672e-5, relative error = 0.158028 %
- block `DISP`, line 2230: ours = -3.74069e-6, reference = -4.54823e-6, relative error = 0.136442 %
- block `DISP`, line 2234: ours = -2.16174e-5, reference = -2.27062e-5, relative error = 0.183963 %
- block `DISP`, line 2234: ours = -4.62401e-6, reference = -5.29399e-6, relative error = 0.113199 %
- block `DISP`, line 2238: ours = -2.13439e-5, reference = -2.25208e-5, relative error = 0.198848 %
- block `DISP`, line 2242: ours = -2.11268e-5, reference = -2.23113e-5, relative error = 0.200132 %
- block `DISP`, line 2246: ours = -2.09741e-5, reference = -2.20779e-5, relative error = 0.186497 %
- ... 2012 further deviations

### scheibe2n2f

fail
- block `DISP`, line 2208: ours = -2.98147e-5, reference = -2.33115e-5, relative error = 1.097924 %
- block `DISP`, line 2208: ours = 2.38994e-6, reference = -1.38288e-7, relative error = 0.426836 %
- block `DISP`, line 2209: ours = -2.98111e-5, reference = -2.3311e-5, relative error = 1.097400 %
- block `DISP`, line 2209: ours = 2.38769e-6, reference = 1.38747e-7, relative error = 0.379685 %
- block `DISP`, line 2210: ours = -2.42233e-5, reference = -2.3302e-5, relative error = 0.155541 %
- block `DISP`, line 2211: ours = -2.42256e-5, reference = -2.32958e-5, relative error = 0.156976 %
- block `DISP`, line 2218: ours = -2.94225e-6, reference = -2.14812e-6, relative error = 0.134072 %
- block `DISP`, line 2222: ours = -3.8397e-6, reference = -2.90735e-6, relative error = 0.157407 %
- block `DISP`, line 2223: ours = -3.83886e-6, reference = -3.17723e-6, relative error = 0.111702 %
- block `DISP`, line 2226: ours = -4.66955e-6, reference = -3.66352e-6, relative error = 0.169846 %
- block `DISP`, line 2227: ours = -4.6694e-6, reference = -3.93022e-6, relative error = 0.124794 %
- block `DISP`, line 2230: ours = -5.46344e-6, reference = -4.4157e-6, relative error = 0.176888 %
- block `DISP`, line 2231: ours = -5.46399e-6, reference = -4.67913e-6, relative error = 0.132507 %
- block `DISP`, line 2234: ours = -6.2346e-6, reference = -5.16299e-6, relative error = 0.180918 %
- block `DISP`, line 2235: ours = -6.23582e-6, reference = -5.42324e-6, relative error = 0.137186 %
- block `DISP`, line 2238: ours = -6.98855e-6, reference = -5.90453e-6, relative error = 0.183013 %
- block `DISP`, line 2239: ours = -6.99034e-6, reference = -6.1618e-6, relative error = 0.139881 %
- block `DISP`, line 2242: ours = -7.72718e-6, reference = -6.63947e-6, relative error = 0.183636 %
- block `DISP`, line 2243: ours = -7.72936e-6, reference = -6.89405e-6, relative error = 0.141024 %
- block `DISP`, line 2246: ours = -8.45014e-6, reference = -7.36699e-6, relative error = 0.182866 %
- ... 2076 further deviations

### section

fail
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 54: ours = -5.15156e0, reference = 1.115825e0, relative error = 8.752176 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 54: ours = -3.631492e0, reference = -2.986587e-2, relative error = 5.029540 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 54: ours = -6.149437e0, reference = 9.96286e-2, relative error = 8.726593 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 55: ours = -2.601009e0, reference = 3.684909e0, relative error = 8.778057 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 55: ours = -3.726715e0, reference = 6.240106e-2, relative error = 5.291363 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 55: ours = -6.241402e0, reference = 4.445723e-2, relative error = 8.777974 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 56: ours = -5.029693e-2, reference = 6.127881e0, relative error = 8.627601 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 56: ours = -3.835164e0, reference = -1.083206e-1, relative error = 5.204402 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 56: ours = -6.319607e0, reference = -1.098906e-1, relative error = 8.671644 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 57: ours = -6.306547e0, reference = -1.092928e-2, relative error = 8.791602 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 57: ours = -3.782682e0, reference = 2.845467e-5, relative error = 5.282418 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 57: ours = -6.295408e0, reference = 1.827143e-2, relative error = 8.816824 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 58: ours = -6.26312e0, reference = -4.289543e-3, relative error = 8.740230 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 58: ours = -3.758604e0, reference = 3.909696e-5, relative error = 5.248809 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 58: ours = -6.258747e0, reference = 1.14488e-2, relative error = 8.756101 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 59: ours = -6.209526e0, reference = -1.122969e-2, relative error = 8.655696 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 59: ours = -3.724402e0, reference = -6.131945e-5, relative error = 5.200907 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 59: ours = -6.198319e0, reference = 1.809957e-2, relative error = 8.681003 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 60: ours = -7.456445e0, reference = -1.134761e0, relative error = 8.828002 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 60: ours = -3.931702e0, reference = 2.99163e-2, relative error = 5.532256 %
- ... 1734 further deviations

### section4

error: ccx-rs exited with exit status: 1: ccx-rs: warning: 1-D/2-D expansion failed (node 1: section thickness is not positive); using the equivalent-element path
ccx-rs: error: solution failed: unsupported nonlinear model for element 1: element type B32 has no total-Lagrangian formulation in the nonlinear driver (supported: C3D*, CPS*, CPE*, CAX*; point elements are linear)

### segdyn

missing reference

### segment

fail
- block `size`, line 0: ours = 6.5e1, reference = 8.3e1, relative error = 21.686747 %
- block `size`, line 0: ours = 7.706e3, reference = 7.661e3, relative error = 0.587391 %

### segment1

fail
- block `displacements (vx,vy,vz) for set NALL and time 0.2000000E+01`, line 167: ours = -1.732776e-6, reference = -1.346943e-6, relative error = 5.453734 %
- block `displacements (vx,vy,vz) for set NALL and time 0.2000000E+01`, line 167: ours = 6.202615e-6, reference = 6.114743e-6, relative error = 1.242067 %
- block `displacements (vx,vy,vz) for set NALL and time 0.2000000E+01`, line 168: ours = -3.708001e-6, reference = -3.48475e-6, relative error = 3.155644 %
- block `displacements (vx,vy,vz) for set NALL and time 0.2000000E+01`, line 168: ours = 5.561844e-6, reference = 4.992232e-6, relative error = 8.051443 %
- block `displacements (vx,vy,vz) for set NALL and time 0.2000000E+01`, line 169: ours = -3.504149e-6, reference = -3.484751e-6, relative error = 0.274190 %
- block `displacements (vx,vy,vz) for set NALL and time 0.2000000E+01`, line 169: ours = 4.597591e-6, reference = 4.822125e-6, relative error = 3.173779 %
- block `displacements (vx,vy,vz) for set NALL and time 0.2000000E+01`, line 169: ours = 6.455393e-6, reference = 1.292082e-6, relative error = 72.983199 %
- block `displacements (vx,vy,vz) for set NALL and time 0.2000000E+01`, line 170: ours = -1.23193e-6, reference = -1.346941e-6, relative error = 1.625676 %
- block `displacements (vx,vy,vz) for set NALL and time 0.2000000E+01`, line 170: ours = 5.461406e-6, reference = 5.906388e-6, relative error = 6.289803 %
- block `displacements (vx,vy,vz) for set NALL and time 0.2000000E+01`, line 170: ours = 8.166593e-6, reference = 1.58261e-6, relative error = 93.064342 %
- block `displacements (vx,vy,vz) for set NALL and time 0.2000000E+01`, line 171: ours = 7.261369e-6, reference = 7.074657e-6, relative error = 2.639167 %
- block `displacements (vx,vy,vz) for set NALL and time 0.2000000E+01`, line 172: ours = 6.377242e-6, reference = 5.81643e-6, relative error = 7.927056 %
- block `displacements (vx,vy,vz) for set NALL and time 0.2000000E+01`, line 173: ours = 5.29607e-6, reference = 5.618237e-6, relative error = 4.553818 %
- block `displacements (vx,vy,vz) for set NALL and time 0.2000000E+01`, line 173: ours = 7.474893e-6, reference = 1.5054e-6, relative error = 84.378550 %
- block `displacements (vx,vy,vz) for set NALL and time 0.2000000E+01`, line 174: ours = 6.272825e-6, reference = 6.833594e-6, relative error = 7.926448 %
- block `displacements (vx,vy,vz) for set NALL and time 0.2000000E+01`, line 174: ours = 9.254261e-6, reference = 1.831054e-6, relative error = 104.926741 %
- block `displacements (vx,vy,vz) for set NALL and time 0.2000000E+01`, line 175: ours = -2.71054e-6, reference = -2.402438e-6, relative error = 4.355010 %
- block `displacements (vx,vy,vz) for set NALL and time 0.2000000E+01`, line 175: ours = 6.312396e-6, reference = 6.003092e-6, relative error = 4.372000 %
- block `displacements (vx,vy,vz) for set NALL and time 0.2000000E+01`, line 176: ours = -3.56722e-6, reference = -3.484749e-6, relative error = 1.165724 %
- block `displacements (vx,vy,vz) for set NALL and time 0.2000000E+01`, line 176: ours = 5.07021e-6, reference = 4.951139e-6, relative error = 1.683064 %
- ... 531 further deviations

### segmentbeam

missing reference

### segmentbeam2

missing reference

### segmentface

missing reference

### segmentlintemp

fail
- block `DISP`, line 1113: ours = -8.03938e-5, reference = -8.68884e-5, relative error = 0.123267 %
- block `DISP`, line 1114: ours = -8.02917e-5, reference = -8.67857e-5, relative error = 0.123256 %
- block `DISP`, line 1115: ours = 1.81484e-6, reference = -4.78095e-6, relative error = 0.125187 %
- block `DISP`, line 1116: ours = 1.81629e-6, reference = -4.77981e-6, relative error = 0.125193 %
- block `DISP`, line 1117: ours = -4.28606e-5, reference = -4.85763e-5, relative error = 0.108483 %
- block `DISP`, line 1118: ours = -8.03483e-5, reference = -8.68428e-5, relative error = 0.123265 %
- block `DISP`, line 1119: ours = -4.23324e-5, reference = -4.80462e-5, relative error = 0.108447 %
- block `DISP`, line 1120: ours = -3.97276e-5, reference = -4.62942e-5, relative error = 0.124633 %
- block `DISP`, line 1121: ours = -3.97238e-5, reference = -4.62902e-5, relative error = 0.124630 %
- block `DISP`, line 1122: ours = 1.26468e-5, reference = 6.77882e-6, relative error = 0.111374 %
- block `DISP`, line 1123: ours = 1.81531e-6, reference = -4.78064e-6, relative error = 0.125191 %
- block `DISP`, line 1124: ours = 1.26456e-5, reference = 6.77784e-6, relative error = 0.111370 %
- block `DISP`, line 1207: ours = 8.64476e-5, reference = 7.98962e-5, relative error = 0.124345 %
- block `DISP`, line 1208: ours = 8.6346e-5, reference = 7.97937e-5, relative error = 0.124362 %
- block `DISP`, line 1209: ours = 4.40048e-5, reference = 3.74149e-5, relative error = 0.125076 %
- block `DISP`, line 1210: ours = 4.39999e-5, reference = 3.74098e-5, relative error = 0.125079 %
- block `DISP`, line 1211: ours = 7.03532e-5, reference = 6.44549e-5, relative error = 0.111949 %
- block `DISP`, line 1212: ours = 8.64023e-5, reference = 7.98506e-5, relative error = 0.124351 %
- block `DISP`, line 1213: ours = 6.9825e-5, reference = 6.39246e-5, relative error = 0.111989 %
- block `DISP`, line 1296: ours = -8.02215e-5, reference = -8.67149e-5, relative error = 0.123244 %
- ... 140 further deviations

### segmentmass

missing reference

### segmentnum

missing reference

### segmentsmooth

fail
- block `STRESS`, line 5788: ours = -4.21618e2, reference = -4.2857e2, relative error = 0.174976 %
- block `STRESS`, line 5788: ours = -1.10466e3, reference = -1.12108e3, relative error = 0.413277 %
- block `STRESS`, line 5788: ours = -3.00721e2, reference = -3.07468e2, relative error = 0.169816 %
- block `STRESS`, line 5788: ours = -2.3894e2, reference = -2.47058e2, relative error = 0.204323 %
- block `STRESS`, line 5788: ours = -8.79866e0, reference = -1.41155e1, relative error = 0.133820 %
- block `STRESS`, line 5789: ours = -4.17139e2, reference = -4.21206e2, relative error = 0.102363 %
- block `STRESS`, line 5789: ours = -1.12331e3, reference = -1.12777e3, relative error = 0.112254 %
- block `STRESS`, line 5789: ours = -3.52011e2, reference = -3.59669e2, relative error = 0.192745 %
- block `STRESS`, line 5791: ours = -5.71449e2, reference = -5.79523e2, relative error = 0.203216 %
- block `STRESS`, line 5791: ours = -1.44686e3, reference = -1.45771e3, relative error = 0.273085 %
- block `STRESS`, line 5791: ours = -4.89064e2, reference = -4.96649e2, relative error = 0.190908 %
- block `STRESS`, line 5791: ours = -3.33216e2, reference = -3.37716e2, relative error = 0.113261 %
- block `STRESS`, line 5793: ours = 9.14508e1, reference = 9.55921e1, relative error = 0.104233 %
- block `STRESS`, line 5794: ours = -6.60044e2, reference = -6.65599e2, relative error = 0.139815 %
- block `STRESS`, line 5794: ours = -1.80424e3, reference = -1.79183e3, relative error = 0.312349 %
- block `STRESS`, line 5794: ours = -5.49827e2, reference = -5.68046e2, relative error = 0.458556 %
- block `STRESS`, line 5794: ours = -3.41054e2, reference = -3.56667e2, relative error = 0.392966 %
- block `STRESS`, line 5794: ours = 2.39249e1, reference = 1.77619e1, relative error = 0.155117 %
- block `STRESS`, line 5795: ours = -9.51715e2, reference = -9.81661e2, relative error = 0.753715 %
- block `STRESS`, line 5795: ours = -2.47086e3, reference = -2.52009e3, relative error = 1.239077 %
- ... 1564 further deviations

### segmentsmooth2

fail
- block `STRESS`, line 5788: ours = 1.87561e1, reference = 1.88418e1, relative error = 0.114489 %
- block `STRESS`, line 5788: ours = -9.19255e0, reference = -8.91583e0, relative error = 0.369679 %
- block `STRESS`, line 5788: ours = 7.71045e0, reference = 7.92062e0, relative error = 0.280772 %
- block `STRESS`, line 5788: ours = 1.78677e0, reference = 1.96094e0, relative error = 0.232679 %
- block `STRESS`, line 5789: ours = 2.23425e1, reference = 2.24568e1, relative error = 0.152697 %
- block `STRESS`, line 5789: ours = -4.24396e-1, reference = -5.25982e-1, relative error = 0.135712 %
- block `STRESS`, line 5794: ours = 2.1877e1, reference = 2.21514e1, relative error = 0.366579 %
- block `STRESS`, line 5794: ours = 7.39039e1, reference = 7.40208e1, relative error = 0.156170 %
- block `STRESS`, line 5794: ours = -1.20441e1, reference = -1.22211e1, relative error = 0.236460 %
- block `STRESS`, line 5794: ours = -9.30453e-2, reference = -1.71876e-2, relative error = 0.101341 %
- block `STRESS`, line 5794: ours = -2.51232e-1, reference = -1.08976e-1, relative error = 0.190044 %
- block `STRESS`, line 5795: ours = 1.79742e1, reference = 1.82538e1, relative error = 0.373526 %
- block `STRESS`, line 5795: ours = -1.14629e1, reference = -1.08949e1, relative error = 0.758808 %
- block `STRESS`, line 5795: ours = 7.13796e1, reference = 7.17437e1, relative error = 0.486412 %
- block `STRESS`, line 5795: ours = -6.64191e0, reference = -7.02838e0, relative error = 0.516297 %
- block `STRESS`, line 5795: ours = -1.30358e0, reference = -1.14818e0, relative error = 0.207604 %
- block `STRESS`, line 5795: ours = -7.83838e-1, reference = -1.07769e0, relative error = 0.392566 %
- block `STRESS`, line 5796: ours = -3.38315e0, reference = -3.50431e0, relative error = 0.161861 %
- block `STRESS`, line 5815: ours = -3.13022e0, reference = -3.61965e0, relative error = 0.653844 %
- block `STRESS`, line 5815: ours = 1.80645e0, reference = 2.04924e0, relative error = 0.324351 %
- ... 4694 further deviations

### segmentsmooth3

fail
- block `STRESS`, line 5788: ours = -4.21618e2, reference = -4.28569e2, relative error = 0.174951 %
- block `STRESS`, line 5788: ours = -1.10466e3, reference = -1.12108e3, relative error = 0.413277 %
- block `STRESS`, line 5788: ours = -3.00721e2, reference = -3.07468e2, relative error = 0.169816 %
- block `STRESS`, line 5788: ours = -2.3894e2, reference = -2.47057e2, relative error = 0.204298 %
- block `STRESS`, line 5788: ours = -8.79861e0, reference = -1.41154e1, relative error = 0.133819 %
- block `STRESS`, line 5789: ours = -4.17139e2, reference = -4.21205e2, relative error = 0.102338 %
- block `STRESS`, line 5789: ours = -1.12331e3, reference = -1.12777e3, relative error = 0.112254 %
- block `STRESS`, line 5789: ours = -3.52011e2, reference = -3.59669e2, relative error = 0.192745 %
- block `STRESS`, line 5791: ours = -5.71449e2, reference = -5.79523e2, relative error = 0.203216 %
- block `STRESS`, line 5791: ours = -1.44686e3, reference = -1.45771e3, relative error = 0.273085 %
- block `STRESS`, line 5791: ours = -4.89064e2, reference = -4.96649e2, relative error = 0.190908 %
- block `STRESS`, line 5791: ours = -3.33216e2, reference = -3.37716e2, relative error = 0.113261 %
- block `STRESS`, line 5793: ours = 9.14507e1, reference = 9.5592e1, relative error = 0.104233 %
- block `STRESS`, line 5794: ours = -6.60045e2, reference = -6.65599e2, relative error = 0.139789 %
- block `STRESS`, line 5794: ours = -1.80424e3, reference = -1.79183e3, relative error = 0.312349 %
- block `STRESS`, line 5794: ours = -5.49827e2, reference = -5.68046e2, relative error = 0.458556 %
- block `STRESS`, line 5794: ours = -3.41054e2, reference = -3.56667e2, relative error = 0.392966 %
- block `STRESS`, line 5794: ours = 2.39249e1, reference = 1.77619e1, relative error = 0.155117 %
- block `STRESS`, line 5795: ours = -9.51716e2, reference = -9.81661e2, relative error = 0.753690 %
- block `STRESS`, line 5795: ours = -2.47086e3, reference = -2.52009e3, relative error = 1.239077 %
- ... 1583 further deviations

### segmentsuper

missing reference

### segmenttet

error: ccx-rs exited with exit status: 1: ccx-rs: error: cyclic symmetry conversion failed: invalid multi-point constraint: *TIE 'T1': cyclic symmetry pairing incomplete: 276 dependent node(s) have no counterpart (first: Some(36))

### segmenttetsms

error: ccx-rs exited with exit status: 1: ccx-rs: error: cyclic symmetry conversion failed: invalid multi-point constraint: *TIE 'T1': cyclic symmetry pairing incomplete: 276 dependent node(s) have no counterpart (first: Some(36))

### segmentunsmooth

fail
- block `ERROR`, line 8981: ours = 1.90512e1, reference = 2.92271e1, relative error = 32.027685 %
- block `ERROR`, line 8984: ours = 1.99083e1, reference = 2.46711e1, relative error = 14.990463 %
- block `ERROR`, line 8985: ours = 1.52338e1, reference = 1.93067e1, relative error = 12.819068 %
- block `ERROR`, line 8986: ours = 1.29799e1, reference = 1.58425e1, relative error = 9.009763 %
- block `ERROR`, line 8987: ours = 1.13008e1, reference = 2.00862e1, relative error = 27.651217 %
- block `ERROR`, line 8988: ours = 2.34747e1, reference = 2.78957e1, relative error = 13.914680 %
- block `ERROR`, line 8989: ours = 1.57447e1, reference = 2.21718e1, relative error = 20.228690 %
- block `ERROR`, line 8990: ours = 6.37957e0, reference = 1.33617e1, relative error = 21.975595 %
- block `ERROR`, line 8991: ours = 1.07018e1, reference = 1.0929e1, relative error = 0.715091 %
- block `ERROR`, line 8992: ours = 1.08794e1, reference = 1.95399e1, relative error = 27.258106 %
- block `ERROR`, line 8995: ours = 1.32152e1, reference = 2.79508e1, relative error = 46.378910 %
- block `ERROR`, line 8998: ours = 2.51379e1, reference = 2.70791e1, relative error = 6.109744 %
- block `ERROR`, line 8999: ours = 2.24944e1, reference = 2.38161e1, relative error = 4.159926 %
- block `ERROR`, line 9000: ours = 2.04875e1, reference = 2.1491e1, relative error = 3.158422 %
- block `ERROR`, line 9001: ours = 1.73527e1, reference = 2.384e1, relative error = 20.418164 %
- block `ERROR`, line 9002: ours = 2.43408e1, reference = 2.7871e1, relative error = 11.110971 %
- block `ERROR`, line 9003: ours = 2.48119e1, reference = 2.66807e1, relative error = 5.881872 %
- block `ERROR`, line 9004: ours = 1.48387e1, reference = 2.02633e1, relative error = 17.073416 %
- block `ERROR`, line 9005: ours = 9.24511e0, reference = 1.52756e1, relative error = 18.980398 %
- block `ERROR`, line 9006: ours = 1.48365e1, reference = 2.12689e1, relative error = 20.245372 %
- ... 2036 further deviations

### segststate

missing reference

### sens3d

fail
- block `STRAINENERGY 0.7242857E+08 0.2414286E+06 ENER_OBJ`, line 11: ours = 6.035714e5, reference = 2.414286e5, relative error = 0.500000 %
- block `SENENER`, line 94: ours = 3.01786e5, reference = 1.20714e5, relative error = 150.000828 %
- block `SENENER`, line 97: ours = 3.01786e5, reference = 1.20714e5, relative error = 150.000828 %
- block `SENENER`, line 98: ours = 3.01786e5, reference = 1.20714e5, relative error = 150.000828 %
- block `SENENER`, line 99: ours = 3.01786e5, reference = 1.20714e5, relative error = 150.000828 %

### sens_disp_orien

fail
- block `DOR1`, line 43: ours = 1.05634e-2, reference = 1.05501e-2, relative error = 0.125677 %
- block `DOR1`, line 43: ours = 1.05634e-2, reference = 1.05827e-2, relative error = 0.182373 %
- block `DOR1`, line 44: ours = 1.05634e-2, reference = 1.05766e-2, relative error = 0.124732 %
- block `DOR1`, line 44: ours = -1.05634e-2, reference = -1.0544e-2, relative error = 0.183318 %
- block `DOR1`, line 49: ours = -1.05634e-2, reference = -1.05501e-2, relative error = 0.125677 %
- block `DOR1`, line 49: ours = -1.05634e-2, reference = -1.05827e-2, relative error = 0.182373 %
- block `DOR1`, line 50: ours = -1.05634e-2, reference = -1.05766e-2, relative error = 0.124732 %
- block `DOR1`, line 50: ours = 1.05634e-2, reference = 1.0544e-2, relative error = 0.183318 %
- block `SOR1`, line 105: ours = -1.01209e0, reference = -9.54075e-1, relative error = 0.438697 %
- block `SOR1`, line 105: ours = -5.14485e-3, reference = 8.19543e-3, relative error = 0.100876 %
- block `SOR1`, line 106: ours = 1.01209e0, reference = 1.0701e0, relative error = 0.438659 %
- block `SOR1`, line 106: ours = 5.14485e-3, reference = 1.84851e-2, relative error = 0.100876 %
- block `SOR1`, line 111: ours = -1.01209e0, reference = -9.54075e-1, relative error = 0.438697 %
- block `SOR1`, line 111: ours = 5.14485e-3, reference = -8.19543e-3, relative error = 0.100876 %
- block `SOR1`, line 112: ours = 1.01209e0, reference = 1.0701e0, relative error = 0.438659 %
- block `SOR1`, line 112: ours = -5.14485e-3, reference = -1.84851e-2, relative error = 0.100876 %
- block `SOR1`, line 123: ours = 1.21603e0, reference = 1.20148e0, relative error = 0.533755 %
- block `SOR1`, line 123: ours = -1.24941e0, reference = -1.27092e0, relative error = 0.789077 %
- block `SOR1`, line 123: ours = 1.40139e-1, reference = 1.49508e-1, relative error = 0.343694 %
- block `SOR1`, line 123: ours = 1.20164e0, reference = 1.21233e0, relative error = 0.392154 %
- ... 104 further deviations

### sens_disp_orien_nlgeom

fail
- block `DOR1`, line 43: ours = 1.05537e-2, reference = 1.05404e-2, relative error = 0.125803 %
- block `DOR1`, line 43: ours = 1.05528e-2, reference = 1.05721e-2, relative error = 0.182556 %
- block `DOR1`, line 44: ours = 1.05537e-2, reference = 1.05669e-2, relative error = 0.124857 %
- block `DOR1`, line 44: ours = -1.05528e-2, reference = -1.05335e-2, relative error = 0.182556 %
- block `DOR1`, line 49: ours = -1.05537e-2, reference = -1.05404e-2, relative error = 0.125803 %
- block `DOR1`, line 49: ours = -1.05528e-2, reference = -1.05721e-2, relative error = 0.182556 %
- block `DOR1`, line 50: ours = -1.05537e-2, reference = -1.05669e-2, relative error = 0.124857 %
- block `DOR1`, line 50: ours = 1.05528e-2, reference = 1.05335e-2, relative error = 0.182556 %
- block `SOR1`, line 105: ours = -1.00776e0, reference = -9.49886e-1, relative error = 0.437247 %
- block `SOR1`, line 105: ours = 2.24625e-2, reference = 3.58625e-2, relative error = 0.101239 %
- block `SOR1`, line 106: ours = 1.00776e0, reference = 1.06562e0, relative error = 0.437141 %
- block `SOR1`, line 106: ours = -2.24625e-2, reference = -9.12317e-3, relative error = 0.100781 %
- block `SOR1`, line 111: ours = -1.00776e0, reference = -9.49886e-1, relative error = 0.437247 %
- block `SOR1`, line 111: ours = -2.24625e-2, reference = -3.58625e-2, relative error = 0.101239 %
- block `SOR1`, line 112: ours = 1.00776e0, reference = 1.06562e0, relative error = 0.437141 %
- block `SOR1`, line 112: ours = 2.24625e-2, reference = 9.12317e-3, relative error = 0.100781 %
- block `SOR1`, line 123: ours = 1.67241e0, reference = 1.65837e0, relative error = 0.535394 %
- block `SOR1`, line 123: ours = -1.14529e0, reference = -1.16655e0, relative error = 0.810717 %
- block `SOR1`, line 123: ours = 1.44372e-1, reference = 1.5376e-1, relative error = 0.357997 %
- block `SOR1`, line 123: ours = 1.23789e0, reference = 1.24852e0, relative error = 0.405359 %
- ... 104 further deviations

### sens_freq_disp_cyc_explicit

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: element error: *DESIGN RESPONSE EIGENFREQUENCY needs a preceding *FREQUENCY step; its sensitivity is not implemented yet

### sens_freq_disp_cyc_implicit

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: element error: *DESIGN RESPONSE EIGENFREQUENCY needs a preceding *FREQUENCY step; its sensitivity is not implemented yet

### sens_freq_orien

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: invalid *SENSITIVITY: no previous *STATIC step with results

### sens_modalstress

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: invalid *SENSITIVITY: no previous *STATIC step with results

### sensitivity_V

fail
- block `STRAINENERGY 0.1980218E+07 0.1690209E+05 ENER_OBJ`, line 11: ours = 2.547668e4, reference = 1.690209e4, relative error = 0.433012 %
- block `SENENER`, line 47: ours = 2.54767e4, reference = 1.69021e4, relative error = 50.730974 %

### sensitivity_VI

fail
- block `STRAINENERGY 0.4537522E+07 0.5393330E+05 ENER_OBJ`, line 11: ours = 6.895819e4, reference = 5.39333e4, relative error = 0.331125 %
- block `SENENER`, line 61: ours = 4.87608e4, reference = 3.81366e4, relative error = 27.858278 %
- block `SENENER`, line 62: ours = 4.87608e4, reference = 3.81366e4, relative error = 27.858278 %

### shell1

fail
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 11: ours = 1.442368e-3, reference = 4.51298e-4, relative error = 3.003778 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 11: ours = -2.745266e-4, reference = -5.471445e-4, relative error = 0.826262 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 11: ours = 1.374531e-2, reference = -1.483703e-2, relative error = 86.628587 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 12: ours = -3.901006e-5, reference = 6.344588e-4, relative error = 2.041178 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 12: ours = 1.317176e-2, reference = -1.267649e-2, relative error = 78.341989 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = 4.670811e-4, reference = 2.725616e-4, relative error = 0.589558 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = -4.845373e-4, reference = -4.220142e-4, relative error = 0.189498 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = 5.512899e-3, reference = -5.920958e-3, relative error = 34.654226 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 15: ours = 6.720871e-4, reference = 6.20446e-4, relative error = 0.156516 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 15: ours = 4.132223e-4, reference = -2.556595e-4, relative error = 2.027276 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 15: ours = 1.333741e-2, reference = -1.320726e-2, relative error = 80.452729 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 16: ours = -1.411516e-5, reference = 4.196115e-4, relative error = 1.314557 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 16: ours = 5.345249e-3, reference = -4.911832e-3, relative error = 31.087603 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 18: ours = -1.038284e-3, reference = 4.51298e-4, relative error = 4.514689 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 18: ours = 4.587654e-4, reference = 5.471445e-4, relative error = 0.267863 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 18: ours = 1.381031e-2, reference = -1.483703e-2, relative error = 86.825592 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 20: ours = -4.354518e-4, reference = 6.20446e-4, relative error = 3.200261 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 20: ours = 7.342146e-4, reference = 2.556595e-4, relative error = 1.450425 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 20: ours = 1.335241e-2, reference = -1.320726e-2, relative error = 80.498192 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 21: ours = -5.067617e-4, reference = 2.725616e-4, relative error = 2.362007 %
- ... 746 further deviations

### shell1lin

fail
- block `size`, line 0: ours = 1.1003e4, reference = 1.13e2, relative error = 9637.168142 %

### shell2

fail
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 10: ours = -3.625754e-7, reference = 3.138574e-7, relative error = 71.576259 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 10: ours = -6.805833e-8, reference = 2.28392e-8, relative error = 9.618258 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 10: ours = -3.50362e-8, reference = 2.192834e-8, relative error = 6.027663 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 13: ours = -3.625754e-7, reference = 3.138574e-7, relative error = 71.576259 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 13: ours = -6.805833e-8, reference = 2.28392e-8, relative error = 9.618258 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 13: ours = 3.50362e-8, reference = -2.192834e-8, relative error = 6.027663 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = -1.753861e-7, reference = 1.575329e-7, relative error = 35.227589 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = 2.224642e-7, reference = -9.256509e-7, relative error = 121.486989 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = -5.355604e-8, reference = 4.670523e-8, relative error = 10.609076 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 16: ours = -1.753861e-7, reference = 1.575329e-7, relative error = 35.227589 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 16: ours = 2.224642e-7, reference = -9.256509e-7, relative error = 121.486989 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 16: ours = 5.355604e-8, reference = -4.670523e-8, relative error = 10.609076 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 17: ours = -3.642185e-7, reference = 3.176247e-7, relative error = 72.148757 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 17: ours = -5.706983e-8, reference = 1.449469e-8, relative error = 7.572549 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 20: ours = -7.473047e-7, reference = 9.450519e-7, relative error = 179.075520 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 20: ours = -2.906735e-8, reference = 7.524903e-9, relative error = 3.871983 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 20: ours = -1.262868e-8, reference = -2.577369e-9, relative error = 1.063572 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 21: ours = -7.473047e-7, reference = 9.450519e-7, relative error = 179.075520 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 21: ours = -2.906735e-8, reference = 7.524903e-9, relative error = 3.871983 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 21: ours = 1.262868e-8, reference = 2.577369e-9, relative error = 1.063572 %
- ... 279 further deviations

### shell4

fail
- block `size`, line 0: ours = 3e1, reference = 1.26e2, relative error = 76.190476 %

### shell5

fail
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 11: ours = -1.760618e-2, reference = -1.789895e-2, relative error = 0.660004 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 12: ours = -1.835465e-2, reference = -1.844791e-2, relative error = 0.210240 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = -6.531263e-3, reference = -6.652336e-3, relative error = 0.272940 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 15: ours = -1.817745e-2, reference = -1.835233e-2, relative error = 0.394240 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 18: ours = -1.760618e-2, reference = -1.789895e-2, relative error = 0.660004 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 20: ours = -1.817745e-2, reference = -1.835233e-2, relative error = 0.394240 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 21: ours = -6.531263e-3, reference = -6.652336e-3, relative error = 0.272940 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 23: ours = -4.253447e-2, reference = -4.315144e-2, relative error = 1.390862 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 24: ours = -4.377289e-2, reference = -4.435881e-2, relative error = 1.320865 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 25: ours = -3.000051e-2, reference = -3.045228e-2, relative error = 1.018445 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 26: ours = -4.337385e-2, reference = -4.395913e-2, relative error = 1.319422 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 27: ours = -3.092301e-2, reference = -3.125073e-2, relative error = 0.738793 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 28: ours = -4.253447e-2, reference = -4.315144e-2, relative error = 1.390862 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 29: ours = -4.337385e-2, reference = -4.395913e-2, relative error = 1.319422 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 30: ours = -3.000051e-2, reference = -3.045228e-2, relative error = 1.018445 %
- block `forces (fx,fy,fz) for set NALL and time 0.1000000E+01`, line 34: ours = -1.78579e-4, reference = 6.73479e-4, relative error = 1.754144 %
- block `forces (fx,fy,fz) for set NALL and time 0.1000000E+01`, line 34: ours = 3.614835e-4, reference = 4.241237e-4, relative error = 0.128958 %
- block `forces (fx,fy,fz) for set NALL and time 0.1000000E+01`, line 34: ours = 6.035044e-3, reference = 5.414503e-3, relative error = 1.277517 %
- block `forces (fx,fy,fz) for set NALL and time 0.1000000E+01`, line 37: ours = 6.795023e-3, reference = 5.095593e-3, relative error = 3.498641 %
- block `forces (fx,fy,fz) for set NALL and time 0.1000000E+01`, line 37: ours = 5.376644e-2, reference = 4.8574e-2, relative error = 10.689752 %
- ... 521 further deviations

### shell7

fail
- block `DISP`, line 54: ours = -7.58924e-4, reference = -7.51753e-4, relative error = 0.115793 %
- block `DISP`, line 57: ours = -1.38905e-3, reference = -1.38132e-3, relative error = 0.124819 %
- block `DISP`, line 62: ours = -3.17926e-5, reference = -2.40565e-5, relative error = 0.124918 %
- block `DISP`, line 65: ours = -6.20363e-3, reference = -6.19296e-3, relative error = 0.172292 %
- block `DISP`, line 66: ours = -3.21958e-3, reference = -3.1816e-3, relative error = 0.613277 %
- block `DISP`, line 67: ours = -3.82249e-3, reference = -3.81255e-3, relative error = 0.160505 %
- block `DISP`, line 68: ours = -4.99306e-3, reference = -4.96823e-3, relative error = 0.400939 %
- block `DISP`, line 69: ours = -1.73734e-3, reference = -1.71199e-3, relative error = 0.409336 %
- block `DISP`, line 70: ours = 7.99884e-4, reference = 8.10562e-4, relative error = 0.172422 %
- block `DISP`, line 71: ours = -1.15161e-3, reference = -1.12677e-3, relative error = 0.401101 %
- block `DISP`, line 72: ours = 8.5185e-4, reference = 8.61788e-4, relative error = 0.160473 %

### shell7rot

fail
- block `DISP`, line 54: ours = 5.36635e-4, reference = 5.31565e-4, relative error = 0.115778 %
- block `DISP`, line 54: ours = -5.36635e-4, reference = -5.31565e-4, relative error = 0.115778 %
- block `DISP`, line 57: ours = 9.82203e-4, reference = 9.76733e-4, relative error = 0.124912 %
- block `DISP`, line 57: ours = -9.82203e-4, reference = -9.76733e-4, relative error = 0.124912 %
- block `DISP`, line 62: ours = 2.24759e-5, reference = 1.70057e-5, relative error = 0.124917 %
- block `DISP`, line 62: ours = -2.24759e-5, reference = -1.70057e-5, relative error = 0.124917 %
- block `DISP`, line 65: ours = 4.38661e-3, reference = 4.37907e-3, relative error = 0.172183 %
- block `DISP`, line 65: ours = -4.38661e-3, reference = -4.37907e-3, relative error = 0.172183 %
- block `DISP`, line 66: ours = 2.27657e-3, reference = 2.24971e-3, relative error = 0.613372 %
- block `DISP`, line 66: ours = -2.27657e-3, reference = -2.24971e-3, relative error = 0.613372 %
- block `DISP`, line 67: ours = 2.7029e-3, reference = 2.69587e-3, relative error = 0.160536 %
- block `DISP`, line 67: ours = -2.7029e-3, reference = -2.69587e-3, relative error = 0.160536 %
- block `DISP`, line 68: ours = 3.53061e-3, reference = 3.51305e-3, relative error = 0.400998 %
- block `DISP`, line 68: ours = -3.53061e-3, reference = -3.51305e-3, relative error = 0.400998 %
- block `DISP`, line 69: ours = 1.22847e-3, reference = 1.21055e-3, relative error = 0.409219 %
- block `DISP`, line 69: ours = -1.22847e-3, reference = -1.21055e-3, relative error = 0.409219 %
- block `DISP`, line 70: ours = -5.65622e-4, reference = -5.73172e-4, relative error = 0.172411 %
- block `DISP`, line 70: ours = 5.65622e-4, reference = 5.73172e-4, relative error = 0.172411 %
- block `DISP`, line 71: ours = 8.14287e-4, reference = 7.96725e-4, relative error = 0.401044 %
- block `DISP`, line 71: ours = -8.14287e-4, reference = -7.96725e-4, relative error = 0.401044 %
- ... 2 further deviations

### shell7rot2

fail
- block `DISP`, line 54: ours = 5.36642e-4, reference = 5.31571e-4, relative error = 0.115800 %
- block `DISP`, line 57: ours = 9.82212e-4, reference = 9.76741e-4, relative error = 0.124934 %
- block `DISP`, line 62: ours = 2.24797e-5, reference = 1.70094e-5, relative error = 0.124918 %
- block `DISP`, line 65: ours = -3.10183e-3, reference = -3.09649e-3, relative error = 0.121943 %
- block `DISP`, line 65: ours = 4.38665e-3, reference = 4.3791e-3, relative error = 0.172410 %
- block `DISP`, line 65: ours = -3.10183e-3, reference = -3.09649e-3, relative error = 0.121943 %
- block `DISP`, line 66: ours = -1.6098e-3, reference = -1.5908e-3, relative error = 0.433879 %
- block `DISP`, line 66: ours = 2.2766e-3, reference = 2.24974e-3, relative error = 0.613368 %
- block `DISP`, line 66: ours = -1.6098e-3, reference = -1.5908e-3, relative error = 0.433879 %
- block `DISP`, line 67: ours = -1.91125e-3, reference = -1.90628e-3, relative error = 0.113494 %
- block `DISP`, line 67: ours = 2.70292e-3, reference = 2.69589e-3, relative error = 0.160535 %
- block `DISP`, line 67: ours = -1.91125e-3, reference = -1.90628e-3, relative error = 0.113494 %
- block `DISP`, line 68: ours = -2.49654e-3, reference = -2.48412e-3, relative error = 0.283620 %
- block `DISP`, line 68: ours = 3.53064e-3, reference = 3.51308e-3, relative error = 0.400996 %
- block `DISP`, line 68: ours = -2.49654e-3, reference = -2.48412e-3, relative error = 0.283620 %
- block `DISP`, line 69: ours = -8.68673e-4, reference = -8.55998e-4, relative error = 0.289443 %
- block `DISP`, line 69: ours = 1.22849e-3, reference = 1.21056e-3, relative error = 0.409445 %
- block `DISP`, line 69: ours = -8.68673e-4, reference = -8.55998e-4, relative error = 0.289443 %
- block `DISP`, line 70: ours = 3.99947e-4, reference = 4.05286e-4, relative error = 0.121920 %
- block `DISP`, line 70: ours = -5.65611e-4, reference = -5.73161e-4, relative error = 0.172410 %
- ... 7 further deviations

### shellbeam

fail
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 10: ours = -2.634948e-7, reference = 2.264067e-7, relative error = 25.150213 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 10: ours = -4.610086e-8, reference = 1.196996e-9, relative error = 2.428144 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 10: ours = 1.086146e-8, reference = -1.922402e-8, relative error = 1.544507 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 13: ours = -3.772063e-7, reference = 3.271071e-7, relative error = 36.157538 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 13: ours = -8.174847e-8, reference = 3.578431e-8, relative error = 6.033814 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 13: ours = 6.355509e-8, reference = -4.845122e-8, relative error = 5.750100 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = -1.324582e-7, reference = 1.186629e-7, relative error = 12.891875 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = 2.380043e-7, reference = -9.519753e-7, relative error = 61.090322 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = -4.848226e-8, reference = 4.168004e-8, relative error = 4.628688 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 16: ours = -1.786003e-7, reference = 1.607731e-7, relative error = 17.422509 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 16: ours = 2.15226e-7, reference = -9.13594e-7, relative error = 57.950554 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 16: ours = 5.726268e-8, reference = -5.034252e-8, relative error = 5.524159 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 17: ours = -3.486391e-7, reference = 3.034616e-7, relative error = 33.477079 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 17: ours = -5.785663e-8, reference = 1.462239e-8, relative error = 3.720876 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 17: ours = 3.379699e-8, reference = -3.096223e-8, relative error = 3.324563 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 20: ours = -7.023263e-7, reference = 9.069958e-7, relative error = 82.618227 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 20: ours = -1.748178e-8, reference = -3.47198e-9, relative error = 0.719225 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 20: ours = 1.227326e-9, reference = -1.498262e-8, relative error = 0.832175 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 21: ours = -7.542266e-7, reference = 9.507063e-7, relative error = 87.526626 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 21: ours = -3.88021e-8, reference = 1.635791e-8, relative error = 2.831765 %
- ... 458 further deviations

### shellf

missing reference

### shellf2

missing reference

### shellnor

fail
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 10: ours = -2.565535e-3, reference = -2.786533e-3, relative error = 5.394420 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 10: ours = 9.234716e-5, reference = 3.621648e-5, relative error = 1.370114 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 13: ours = -2.565535e-3, reference = -2.786533e-3, relative error = 5.394420 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 13: ours = -9.234716e-5, reference = -3.621648e-5, relative error = 1.370114 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = -1.273081e-3, reference = -1.393465e-3, relative error = 2.938496 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 14: ours = -6.962921e-5, reference = -7.693726e-5, relative error = 0.178385 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 16: ours = -1.273081e-3, reference = -1.393465e-3, relative error = 2.938496 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 16: ours = 6.962921e-5, reference = 7.693726e-5, relative error = 0.178385 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 17: ours = -4.339359e-3, reference = -4.096789e-3, relative error = 5.920979 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 20: ours = -1.273081e-3, reference = -1.393465e-3, relative error = 2.938496 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 20: ours = -6.96292e-5, reference = -7.693726e-5, relative error = 0.178385 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 21: ours = -1.273081e-3, reference = -1.393465e-3, relative error = 2.938496 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 21: ours = 6.96292e-5, reference = 7.693726e-5, relative error = 0.178385 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 26: ours = -3.246431e0, reference = -1.012936e0, relative error = 16.093666 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 26: ours = -5.059273e0, reference = 3.488764e0, relative error = 61.593712 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 26: ours = -2.308173e0, reference = 4.719914e0, relative error = 50.641565 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 26: ours = -2.545869e1, reference = -6.997217e-1, relative error = 178.403155 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 26: ours = 1.230523e0, reference = -9.615594e-1, relative error = 15.795263 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 26: ours = -2.162262e1, reference = -3.752297e-1, relative error = 153.100138 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 27: ours = -2.968663e0, reference = -1.206658e1, relative error = 65.555926 %
- ... 89 further deviations

### simplebeam

fail
- block `size`, line 0: ours = 5.9e1, reference = 6.7e1, relative error = 11.940299 %

### simplebeampipe1

fail
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 43: ours = -2.586532e1, reference = -7.730233e1, relative error = 0.182219 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 45: ours = 2.586532e1, reference = 7.730233e1, relative error = 0.182219 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 47: ours = -2.586532e1, reference = -7.730233e1, relative error = 0.182219 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 49: ours = 2.586532e1, reference = 7.730233e1, relative error = 0.182219 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 51: ours = -1.256792e2, reference = -6.50928e1, relative error = 0.214632 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 53: ours = 1.256792e2, reference = 6.50928e1, relative error = 0.214632 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 55: ours = -1.256792e2, reference = -6.50928e1, relative error = 0.214632 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 57: ours = 1.256792e2, reference = 6.50928e1, relative error = 0.214632 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 59: ours = -1.796895e1, reference = -7.476584e1, relative error = 0.201207 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 60: ours = -4.426513e1, reference = -5.870947e0, relative error = 0.136014 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 61: ours = 1.796895e1, reference = 7.476584e1, relative error = 0.201207 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 63: ours = -1.796895e1, reference = -7.476584e1, relative error = 0.201207 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 64: ours = 4.426513e1, reference = 5.870947e0, relative error = 0.136014 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 65: ours = 1.796895e1, reference = 7.476584e1, relative error = 0.201207 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 67: ours = 3.800962e1, reference = 2.52178e0, relative error = 0.125718 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 67: ours = -1.271966e2, reference = -6.821986e1, relative error = 0.208930 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 68: ours = 5.353853e1, reference = 3.627643e0, relative error = 0.176813 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 69: ours = 3.800962e1, reference = 2.52178e0, relative error = 0.125718 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 69: ours = 1.271966e2, reference = 6.821986e1, relative error = 0.208930 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 71: ours = -3.800962e1, reference = -2.52178e0, relative error = 0.125718 %
- ... 300 further deviations

### simplebeampipe3

missing reference

### simplebeampipe5

fail
- block `ERROR`, line 121: ours = 5.81189e1, reference = 5.73361e1, relative error = 1.211768 %
- block `ERROR`, line 122: ours = 5.81189e1, reference = 6.08273e1, relative error = 4.192583 %
- block `ERROR`, line 123: ours = 6.39054e1, reference = 6.43185e1, relative error = 0.639476 %
- block `ERROR`, line 124: ours = 6.39054e1, reference = 6.44132e1, relative error = 0.786071 %
- block `ERROR`, line 125: ours = 6.40597e1, reference = 6.45079e1, relative error = 0.693810 %
- block `ERROR`, line 126: ours = 6.40597e1, reference = 6.45324e1, relative error = 0.731736 %
- block `ERROR`, line 127: ours = 6.40597e1, reference = 6.45568e1, relative error = 0.769507 %
- block `ERROR`, line 128: ours = 6.40288e1, reference = 6.45641e1, relative error = 0.828640 %
- block `ERROR`, line 129: ours = 6.40288e1, reference = 6.45715e1, relative error = 0.840095 %
- block `ERROR`, line 130: ours = 6.39678e1, reference = 6.45755e1, relative error = 0.940715 %
- block `ERROR`, line 131: ours = 6.39678e1, reference = 6.45795e1, relative error = 0.946907 %
- block `ERROR`, line 132: ours = 6.38751e1, reference = 6.45804e1, relative error = 1.091799 %
- block `ERROR`, line 133: ours = 6.38878e1, reference = 6.45814e1, relative error = 1.073688 %
- block `ERROR`, line 134: ours = 6.38878e1, reference = 6.45843e1, relative error = 1.078177 %
- block `ERROR`, line 135: ours = 6.39606e1, reference = 6.45872e1, relative error = 0.969972 %
- block `ERROR`, line 136: ours = 6.39606e1, reference = 6.45872e1, relative error = 0.969972 %
- block `ERROR`, line 137: ours = 6.39606e1, reference = 6.45872e1, relative error = 0.969972 %
- block `ERROR`, line 138: ours = 6.37923e1, reference = 6.45935e1, relative error = 1.240252 %
- block `ERROR`, line 139: ours = 6.39011e1, reference = 6.45998e1, relative error = 1.081582 %
- block `ERROR`, line 140: ours = 6.39011e1, reference = 6.45998e1, relative error = 1.081582 %
- ... 1 further deviations

### slant

fail
- block `static temperatures for set NALL and time 0.1000000E+01`, line 607: ours = 4.793874e-2, reference = 4.777328e-2, relative error = 0.111287 %
- block `static temperatures for set NALL and time 0.1000000E+01`, line 608: ours = 4.793874e-2, reference = 4.777328e-2, relative error = 0.111287 %
- block `static temperatures for set NALL and time 0.1000000E+01`, line 613: ours = 6.830173e-2, reference = 6.807067e-2, relative error = 0.155409 %
- block `static temperatures for set NALL and time 0.1000000E+01`, line 614: ours = 6.830173e-2, reference = 6.807067e-2, relative error = 0.155409 %
- block `static temperatures for set NALL and time 0.1000000E+01`, line 619: ours = 8.894446e-2, reference = 8.865842e-2, relative error = 0.192389 %
- block `static temperatures for set NALL and time 0.1000000E+01`, line 620: ours = 8.894446e-2, reference = 8.865842e-2, relative error = 0.192389 %
- block `static temperatures for set NALL and time 0.1000000E+01`, line 625: ours = 1.075145e-1, reference = 1.07202e-1, relative error = 0.210185 %
- block `static temperatures for set NALL and time 0.1000000E+01`, line 626: ours = 1.075145e-1, reference = 1.07202e-1, relative error = 0.210185 %
- block `static temperatures for set NALL and time 0.1000000E+01`, line 631: ours = 1.197322e-1, reference = 1.194395e-1, relative error = 0.196868 %
- block `static temperatures for set NALL and time 0.1000000E+01`, line 632: ours = 1.197322e-1, reference = 1.194395e-1, relative error = 0.196868 %
- block `static temperatures for set NALL and time 0.1000000E+01`, line 637: ours = 1.177456e-1, reference = 1.175247e-1, relative error = 0.148576 %
- block `static temperatures for set NALL and time 0.1000000E+01`, line 638: ours = 1.177456e-1, reference = 1.175247e-1, relative error = 0.148576 %
- block `static temperatures for set NALL and time 0.1000000E+01`, line 809: ours = 1.130173e-1, reference = 1.13194e-1, relative error = 0.118847 %
- block `static temperatures for set NALL and time 0.1000000E+01`, line 810: ours = 1.130173e-1, reference = 1.13194e-1, relative error = 0.118847 %
- block `static temperatures for set NALL and time 0.1000000E+01`, line 813: ours = 1.255731e-1, reference = 1.258889e-1, relative error = 0.212405 %
- block `static temperatures for set NALL and time 0.1000000E+01`, line 814: ours = 1.255731e-1, reference = 1.258889e-1, relative error = 0.212405 %
- block `static temperatures for set NALL and time 0.1000000E+01`, line 817: ours = 1.233306e-1, reference = 1.23769e-1, relative error = 0.294865 %
- block `static temperatures for set NALL and time 0.1000000E+01`, line 818: ours = 1.233306e-1, reference = 1.23769e-1, relative error = 0.294865 %
- block `static temperatures for set NALL and time 0.1000000E+01`, line 821: ours = 9.090049e-2, reference = 9.128436e-2, relative error = 0.258188 %
- block `static temperatures for set NALL and time 0.1000000E+01`, line 822: ours = 9.090049e-2, reference = 9.128436e-2, relative error = 0.258188 %
- ... 36 further deviations

### solidshell2

fail
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 91: ours = 3.28412e-2, reference = 3.175763e-2, relative error = 1.083570 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 92: ours = 3.034319e-2, reference = 2.907841e-2, relative error = 1.264780 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 93: ours = 1.007459e-2, reference = 9.726188e-3, relative error = 0.348402 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 94: ours = 3.264158e-2, reference = 3.15579e-2, relative error = 1.083680 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 95: ours = 8.551885e-3, reference = 8.105285e-3, relative error = 0.446600 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 97: ours = -5.781415e-3, reference = -5.908251e-3, relative error = 0.126836 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 98: ours = 6.46521e-2, reference = 6.351206e-2, relative error = 1.140040 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 100: ours = 6.301677e-2, reference = 6.173189e-2, relative error = 1.284880 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 101: ours = 3.034319e-2, reference = 2.907841e-2, relative error = 1.264780 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 102: ours = 8.551885e-3, reference = 8.105285e-3, relative error = 0.446600 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 103: ours = 3.264158e-2, reference = 3.15579e-2, relative error = 1.083680 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 104: ours = -5.781415e-3, reference = -5.908251e-3, relative error = 0.126836 %
- block `displacements (vx,vy,vz) for set NALL and time 0.1000000E+01`, line 105: ours = 6.301677e-2, reference = 6.173189e-2, relative error = 1.284880 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 110: ours = 2.07883e1, reference = 1.92478e1, relative error = 0.168054 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 110: ours = 1.29323e0, reference = 2.364342e0, relative error = 0.116848 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 110: ours = -3.741241e0, reference = 1.33905e0, relative error = 0.554210 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 110: ours = -1.836409e1, reference = -1.734234e1, relative error = 0.111463 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 111: ours = 1.932688e1, reference = 1.822731e1, relative error = 0.119952 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 111: ours = -1.268022e0, reference = -1.114173e-1, relative error = 0.126174 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 111: ours = -1.740147e1, reference = -1.19938e1, relative error = 0.589924 %
- ... 515 further deviations

### spring3

missing reference

### spring4

missing reference

### spring5

missing reference

### submodel_2d3d

fail
- block `displacements (vx,vy,vz) for set INTERFACE and time 0.1000000E+01`, line 10: ours = 2.51856e-1, reference = 2.505434e-1, relative error = 0.100992 %
- block `displacements (vx,vy,vz) for set INTERFACE and time 0.1000000E+01`, line 15: ours = 1.164701e0, reference = 1.163351e0, relative error = 0.103869 %
- block `displacements (vx,vy,vz) for set INTERFACE and time 0.1000000E+01`, line 15: ours = 2.021411e-1, reference = 2.050192e-1, relative error = 0.221442 %
- block `displacements (vx,vy,vz) for set INTERFACE and time 0.1000000E+01`, line 27: ours = 1.220788e0, reference = 1.22227e0, relative error = 0.114025 %
- block `displacements (vx,vy,vz) for set INTERFACE and time 0.1000000E+01`, line 29: ours = 1.201978e0, reference = 1.200397e0, relative error = 0.121643 %
- block `displacements (vx,vy,vz) for set INTERFACE and time 0.1000000E+01`, line 33: ours = 1.268912e0, reference = 1.2675e0, relative error = 0.108640 %
- block `displacements (vx,vy,vz) for set INTERFACE and time 0.1000000E+01`, line 42: ours = 0e0, reference = 1.160576e0, relative error = 89.294997 %
- block `displacements (vx,vy,vz) for set INTERFACE and time 0.1000000E+01`, line 42: ours = 0e0, reference = 1.559442e-1, relative error = 11.998384 %
- block `displacements (vx,vy,vz) for set INTERFACE and time 0.1000000E+01`, line 42: ours = 0e0, reference = 5.067183e-2, relative error = 3.898703 %
- block `displacements (vx,vy,vz) for set INTERFACE and time 0.1000000E+01`, line 43: ours = 1.574319e-1, reference = 1.559442e-1, relative error = 0.114464 %
- block `displacements (vx,vy,vz) for set INTERFACE and time 0.1000000E+01`, line 44: ours = 0e0, reference = 1.162665e0, relative error = 89.455725 %
- block `displacements (vx,vy,vz) for set INTERFACE and time 0.1000000E+01`, line 44: ours = 0e0, reference = 1.759561e-1, relative error = 13.538105 %
- block `displacements (vx,vy,vz) for set INTERFACE and time 0.1000000E+01`, line 44: ours = 0e0, reference = 5.076306e-2, relative error = 3.905722 %
- block `displacements (vx,vy,vz) for set INTERFACE and time 0.1000000E+01`, line 46: ours = 0e0, reference = 1.161857e0, relative error = 89.393557 %
- block `displacements (vx,vy,vz) for set INTERFACE and time 0.1000000E+01`, line 46: ours = 0e0, reference = 1.660166e-1, relative error = 12.773357 %
- block `displacements (vx,vy,vz) for set INTERFACE and time 0.1000000E+01`, line 46: ours = 0e0, reference = 5.072776e-2, relative error = 3.903006 %
- block `displacements (vx,vy,vz) for set INTERFACE and time 0.1000000E+01`, line 47: ours = 0e0, reference = 1.162844e0, relative error = 89.469497 %
- block `displacements (vx,vy,vz) for set INTERFACE and time 0.1000000E+01`, line 47: ours = 0e0, reference = 1.954849e-1, relative error = 15.040655 %
- block `displacements (vx,vy,vz) for set INTERFACE and time 0.1000000E+01`, line 47: ours = 0e0, reference = 5.077085e-2, relative error = 3.906321 %
- block `displacements (vx,vy,vz) for set INTERFACE and time 0.1000000E+01`, line 49: ours = 0e0, reference = 1.162986e0, relative error = 89.480423 %
- ... 1401 further deviations

### submodel_2d3d_thermal

fail
- block `temperatures for set INTERFACE and time 0.1000000E+01`, line 10: ours = 0e0, reference = 4.762286e2, relative error = 92.924068 %
- block `temperatures for set INTERFACE and time 0.1000000E+01`, line 11: ours = 0e0, reference = 4.766721e2, relative error = 93.010606 %
- block `temperatures for set INTERFACE and time 0.1000000E+01`, line 12: ours = 0e0, reference = 4.77203e2, relative error = 93.114198 %
- block `temperatures for set INTERFACE and time 0.1000000E+01`, line 13: ours = 0e0, reference = 4.778384e2, relative error = 93.238180 %
- block `temperatures for set INTERFACE and time 0.1000000E+01`, line 14: ours = 0e0, reference = 4.785125e2, relative error = 93.369714 %
- block `temperatures for set INTERFACE and time 0.1000000E+01`, line 15: ours = 0e0, reference = 4.791822e2, relative error = 93.500389 %
- block `temperatures for set INTERFACE and time 0.1000000E+01`, line 16: ours = 0e0, reference = 4.798847e2, relative error = 93.637464 %
- block `temperatures for set INTERFACE and time 0.1000000E+01`, line 17: ours = 0e0, reference = 4.80645e2, relative error = 93.785818 %
- block `temperatures for set INTERFACE and time 0.1000000E+01`, line 18: ours = 0e0, reference = 4.813614e2, relative error = 93.925605 %
- block `temperatures for set INTERFACE and time 0.1000000E+01`, line 19: ours = 0e0, reference = 4.820004e2, relative error = 94.050290 %
- block `temperatures for set INTERFACE and time 0.1000000E+01`, line 20: ours = 0e0, reference = 4.826358e2, relative error = 94.174272 %
- block `temperatures for set INTERFACE and time 0.1000000E+01`, line 21: ours = 0e0, reference = 4.971021e2, relative error = 96.997008 %
- block `temperatures for set INTERFACE and time 0.1000000E+01`, line 22: ours = 0e0, reference = 4.96802e2, relative error = 96.938451 %
- block `temperatures for set INTERFACE and time 0.1000000E+01`, line 23: ours = 0e0, reference = 4.966132e2, relative error = 96.901611 %
- block `temperatures for set INTERFACE and time 0.1000000E+01`, line 24: ours = 0e0, reference = 4.965027e2, relative error = 96.880050 %
- block `temperatures for set INTERFACE and time 0.1000000E+01`, line 25: ours = 0e0, reference = 4.96167e2, relative error = 96.814547 %
- block `temperatures for set INTERFACE and time 0.1000000E+01`, line 26: ours = 0e0, reference = 4.790705e2, relative error = 93.478593 %
- block `temperatures for set INTERFACE and time 0.1000000E+01`, line 27: ours = 0e0, reference = 4.771846e2, relative error = 93.110607 %
- block `temperatures for set INTERFACE and time 0.1000000E+01`, line 28: ours = 0e0, reference = 4.757694e2, relative error = 92.834467 %
- block `temperatures for set INTERFACE and time 0.1000000E+01`, line 29: ours = 0e0, reference = 4.741454e2, relative error = 92.517584 %
- ... 416 further deviations

### submodelbeamp

fail
- block `forces (fx,fy,fz) for set NSECTIONFORCE and time 0.1000000E+01`, line 10: ours = 3.181355e-1, reference = -1.155875e-1, relative error = 1.388260 %
- block `forces (fx,fy,fz) for set NSECTIONFORCE and time 0.1000000E+01`, line 10: ours = -3.115342e0, reference = -3.828243e-1, relative error = 8.746237 %
- block `forces (fx,fy,fz) for set NSECTIONFORCE and time 0.1000000E+01`, line 10: ours = -4.927564e0, reference = -2.261787e0, relative error = 8.532613 %
- block `forces (fx,fy,fz) for set NSECTIONFORCE and time 0.1000000E+01`, line 11: ours = 1.39264e0, reference = 1.155875e-1, relative error = 4.087587 %
- block `forces (fx,fy,fz) for set NSECTIONFORCE and time 0.1000000E+01`, line 11: ours = -8.02004e0, reference = -3.828243e-1, relative error = 24.445184 %
- block `forces (fx,fy,fz) for set NSECTIONFORCE and time 0.1000000E+01`, line 11: ours = 2.149396e0, reference = -2.261787e0, relative error = 14.119305 %
- block `forces (fx,fy,fz) for set NSECTIONFORCE and time 0.1000000E+01`, line 12: ours = -2.600456e-1, reference = -1.155875e-1, relative error = 0.462381 %
- block `forces (fx,fy,fz) for set NSECTIONFORCE and time 0.1000000E+01`, line 12: ours = -1.267364e1, reference = -3.828243e-1, relative error = 39.340417 %
- block `forces (fx,fy,fz) for set NSECTIONFORCE and time 0.1000000E+01`, line 12: ours = -5.943268e0, reference = 2.261787e0, relative error = 26.262723 %
- block `forces (fx,fy,fz) for set NSECTIONFORCE and time 0.1000000E+01`, line 13: ours = 7.329834e0, reference = 1.155875e-1, relative error = 23.091345 %
- block `forces (fx,fy,fz) for set NSECTIONFORCE and time 0.1000000E+01`, line 13: ours = -1.998663e1, reference = -3.828243e-1, relative error = 62.747820 %
- block `forces (fx,fy,fz) for set NSECTIONFORCE and time 0.1000000E+01`, line 13: ours = -9.706592e0, reference = 2.261787e0, relative error = 38.308362 %
- block `forces (fx,fy,fz) for set NSECTIONFORCE and time 0.1000000E+01`, line 14: ours = -3.147864e0, reference = -5.371138e-1, relative error = 8.356484 %
- block `forces (fx,fy,fz) for set NSECTIONFORCE and time 0.1000000E+01`, line 14: ours = -1.841902e-2, reference = 5.699935e-1, relative error = 1.883390 %
- block `forces (fx,fy,fz) for set NSECTIONFORCE and time 0.1000000E+01`, line 14: ours = 2.069789e1, reference = 2.104481e1, relative error = 1.110421 %
- block `forces (fx,fy,fz) for set NSECTIONFORCE and time 0.1000000E+01`, line 15: ours = -1.340005e1, reference = -8.437386e-1, relative error = 40.190215 %
- block `forces (fx,fy,fz) for set NSECTIONFORCE and time 0.1000000E+01`, line 15: ours = 2.920493e-1, reference = -4.00534e0, relative error = 13.755075 %
- block `forces (fx,fy,fz) for set NSECTIONFORCE and time 0.1000000E+01`, line 16: ours = 3.789484e0, reference = 5.371138e-1, relative error = 10.410180 %
- block `forces (fx,fy,fz) for set NSECTIONFORCE and time 0.1000000E+01`, line 16: ours = 7.795589e0, reference = 5.699935e-1, relative error = 23.127671 %
- block `forces (fx,fy,fz) for set NSECTIONFORCE and time 0.1000000E+01`, line 16: ours = -1.227433e0, reference = 2.104481e1, relative error = 71.288949 %
- ... 30 further deviations

### submodelbeampdouble

error: ccx-rs exited with exit status: 1: ccx-rs: error: failed to read global mesh 'beampdouble.frd.ref': cannot read FRD file 'beampdouble.frd.ref': stream did not contain valid UTF-8: stream did not contain valid UTF-8

### submodeltwobeam

fail
- block `DISP`, line 73: ours = 3.65042e-4, reference = 3.79556e-4, relative error = 0.622953 %
- block `DISP`, line 73: ours = -7.40387e-4, reference = -7.74442e-4, relative error = 1.461670 %
- block `DISP`, line 73: ours = -1.5166e-3, reference = -1.50185e-3, relative error = 0.633083 %
- block `DISP`, line 76: ours = 3.41339e-4, reference = 4.89719e-4, relative error = 6.368596 %
- block `DISP`, line 76: ours = -7.70761e-4, reference = -9.83341e-4, relative error = 9.124114 %
- block `DISP`, line 76: ours = -2.17011e-3, reference = -2.203e-3, relative error = 1.411667 %
- block `DISP`, line 77: ours = 7.79509e-4, reference = 7.74442e-4, relative error = 0.217480 %
- block `DISP`, line 77: ours = -3.68418e-4, reference = -3.79556e-4, relative error = 0.478052 %
- block `DISP`, line 80: ours = 9.68025e-4, reference = 9.83341e-4, relative error = 0.657376 %
- block `DISP`, line 80: ours = -3.49437e-4, reference = -4.89719e-4, relative error = 6.021023 %
- block `DISP`, line 80: ours = -2.19712e-3, reference = -2.203e-3, relative error = 0.252375 %
- block `DISP`, line 82: ours = -3.63541e-4, reference = -3.88269e-4, relative error = 1.061347 %
- block `DISP`, line 82: ours = -1.51341e-3, reference = -1.51881e-3, relative error = 0.231773 %
- block `DISP`, line 84: ours = -1.52624e-3, reference = -1.51881e-3, relative error = 0.318902 %
- block `DISP`, line 86: ours = -3.34327e-4, reference = -4.93161e-4, relative error = 6.817290 %
- block `DISP`, line 86: ours = -2.05913e-3, reference = -2.03628e-3, relative error = 0.980741 %
- block `DISP`, line 88: ours = 4.90639e-4, reference = 4.93161e-4, relative error = 0.108246 %
- block `DISP`, line 88: ours = -2.02338e-3, reference = -2.03628e-3, relative error = 0.553679 %
- block `DISP`, line 93: ours = 3.41339e-4, reference = 4.89719e-4, relative error = 6.368596 %
- block `DISP`, line 93: ours = -7.70761e-4, reference = -9.83341e-4, relative error = 9.124114 %
- ... 293 further deviations

### submodeltwobeamnlgeom

fail
- block `DISP`, line 73: ours = 1.82521e-4, reference = 1.89778e-4, relative error = 0.622956 %
- block `DISP`, line 73: ours = -3.70194e-4, reference = -3.87221e-4, relative error = 1.461633 %
- block `DISP`, line 73: ours = -7.583e-4, reference = -7.50925e-4, relative error = 0.633085 %
- block `DISP`, line 76: ours = 1.7067e-4, reference = 2.44859e-4, relative error = 6.368537 %
- block `DISP`, line 76: ours = -3.8538e-4, reference = -4.91671e-4, relative error = 9.124239 %
- block `DISP`, line 76: ours = -1.08506e-3, reference = -1.1015e-3, relative error = 1.411244 %
- block `DISP`, line 77: ours = 3.89754e-4, reference = 3.87221e-4, relative error = 0.217438 %
- block `DISP`, line 77: ours = -1.84209e-4, reference = -1.89778e-4, relative error = 0.478054 %
- block `DISP`, line 80: ours = 4.84012e-4, reference = 4.91671e-4, relative error = 0.657464 %
- block `DISP`, line 80: ours = -1.74719e-4, reference = -2.44859e-4, relative error = 6.020963 %
- block `DISP`, line 80: ours = -1.09856e-3, reference = -1.1015e-3, relative error = 0.252376 %
- block `DISP`, line 82: ours = -1.8177e-4, reference = -1.94134e-4, relative error = 1.061351 %
- block `DISP`, line 82: ours = -7.56707e-4, reference = -7.59405e-4, relative error = 0.231602 %
- block `DISP`, line 84: ours = -7.63118e-4, reference = -7.59405e-4, relative error = 0.318732 %
- block `DISP`, line 86: ours = -1.67163e-4, reference = -2.4658e-4, relative error = 6.817319 %
- block `DISP`, line 86: ours = -1.02956e-3, reference = -1.01814e-3, relative error = 0.980316 %
- block `DISP`, line 88: ours = 2.4532e-4, reference = 2.4658e-4, relative error = 0.108161 %
- block `DISP`, line 88: ours = -1.01169e-3, reference = -1.01814e-3, relative error = 0.553681 %
- block `DISP`, line 93: ours = 1.7067e-4, reference = 2.44859e-4, relative error = 6.368537 %
- block `DISP`, line 93: ours = -3.8538e-4, reference = -4.91671e-4, relative error = 9.124239 %
- ... 608 further deviations

### submodeltwobeamtemp

fail
- block `NDTEMP`, line 66: ours = 0e0, reference = 4e2, relative error = 80.000000 %
- block `NDTEMP`, line 67: ours = 0e0, reference = 4.3882e2, relative error = 87.764000 %
- block `NDTEMP`, line 68: ours = 0e0, reference = 4.48474e2, relative error = 89.694800 %
- block `NDTEMP`, line 69: ours = 0e0, reference = 4.4223e2, relative error = 88.446000 %
- block `NDTEMP`, line 70: ours = 0e0, reference = 4.26895e2, relative error = 85.379000 %
- block `NDTEMP`, line 71: ours = 0e0, reference = 4.3863e2, relative error = 87.726000 %
- block `NDTEMP`, line 72: ours = 0e0, reference = 4.51526e2, relative error = 90.305200 %
- block `NDTEMP`, line 73: ours = 0e0, reference = 4.5e2, relative error = 90.000000 %
- block `NDTEMP`, line 74: ours = 0e0, reference = 4.27184e2, relative error = 85.436800 %
- block `NDTEMP`, line 75: ours = 0e0, reference = 4.40273e2, relative error = 88.054600 %
- block `NDTEMP`, line 76: ours = 0e0, reference = 4.39565e2, relative error = 87.913000 %
- block `NDTEMP`, line 77: ours = 0e0, reference = 4.48213e2, relative error = 89.642600 %
- block `NDTEMP`, line 78: ours = 0e0, reference = 4.53183e2, relative error = 90.636600 %
- block `NDTEMP`, line 79: ours = 0e0, reference = 4.361e2, relative error = 87.220000 %
- block `NDTEMP`, line 80: ours = 0e0, reference = 4.37468e2, relative error = 87.493600 %
- block `NDTEMP`, line 81: ours = 0e0, reference = 4.36389e2, relative error = 87.277800 %
- block `NDTEMP`, line 82: ours = 0e0, reference = 4.42971e2, relative error = 88.594200 %
- block `NDTEMP`, line 83: ours = 0e0, reference = 4.51787e2, relative error = 90.357400 %
- block `NDTEMP`, line 84: ours = 0e0, reference = 4.46817e2, relative error = 89.363400 %
- block `NDTEMP`, line 85: ours = 0e0, reference = 4.5e2, relative error = 90.000000 %
- ... 20 further deviations

### substructure

fail
- block `size`, line 0: ours = 3e0, reference = 5.51e2, relative error = 99.455535 %

### substructure2

fail
- block `size`, line 0: ours = 3e0, reference = 8.001e3, relative error = 99.962505 %

### swing

error: ccx-rs exited with exit status: 1: ccx-rs: warning: 1-D/2-D expansion failed (node 1: section thickness is not positive); using the equivalent-element path
ccx-rs: error: solution failed: unsupported nonlinear model for element 1: element type B32 has no total-Lagrangian formulation in the nonlinear driver (supported: C3D*, CPS*, CPE*, CAX*; point elements are linear)

### tempdiscon

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: heat transfer failed: singular heat-transfer matrix: zero pivot 0.000e0 at node 8; check that every free node is connected to an element and that at least one temperature is prescribed: singular heat-transfer matrix: zero pivot 0.000e0 at node 8; check that every free node is connected to an element and that at least one temperature is prescribed

### tensor_elastic_full

fail
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 10: ours = 0e0, reference = 2.59244e3, relative error = 100.000000 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 10: ours = 0e0, reference = 1.135701e2, relative error = 4.380819 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 10: ours = 0e0, reference = 1.209122e3, relative error = 46.640308 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 10: ours = 0e0, reference = 1.46374e3, relative error = 56.461866 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 10: ours = 0e0, reference = -6.829129e1, relative error = 2.634248 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 10: ours = 0e0, reference = 7.255758e2, relative error = 27.988142 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 11: ours = -2.98389e-4, reference = 2.59244e3, relative error = 100.000012 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 11: ours = 7.498873e-3, reference = 1.135701e2, relative error = 4.380530 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 11: ours = 0e0, reference = 1.209122e3, relative error = 46.640308 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 11: ours = 0e0, reference = 1.46374e3, relative error = 56.461866 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 11: ours = 0e0, reference = -6.829129e1, relative error = 2.634248 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 11: ours = 0e0, reference = 7.255758e2, relative error = 27.988142 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 12: ours = 2.968407e-2, reference = 3e0, relative error = 0.114576 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 12: ours = -5.248289e-3, reference = 2.59244e3, relative error = 100.000202 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 12: ours = 6.743511e-3, reference = 1.135701e2, relative error = 4.380559 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 12: ours = 0e0, reference = 1.209122e3, relative error = 46.640308 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 12: ours = 0e0, reference = 1.46374e3, relative error = 56.461866 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 12: ours = 0e0, reference = -6.829129e1, relative error = 2.634248 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 12: ours = 0e0, reference = 7.255758e2, relative error = 27.988142 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 13: ours = 4e0, reference = 1e0, relative error = 0.115721 %
- ... 90 further deviations

### tensor_elastic_rotated

fail
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 10: ours = 0e0, reference = 2.59244e3, relative error = 100.000000 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 10: ours = 0e0, reference = 1.135701e2, relative error = 4.380819 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 10: ours = 0e0, reference = 1.209122e3, relative error = 46.640308 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 10: ours = 0e0, reference = 1.46374e3, relative error = 56.461866 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 10: ours = 0e0, reference = -6.829129e1, relative error = 2.634248 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 10: ours = 0e0, reference = 7.255758e2, relative error = 27.988142 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 11: ours = -2.98389e-4, reference = 2.59244e3, relative error = 100.000012 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 11: ours = 7.498873e-3, reference = 1.135701e2, relative error = 4.380530 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 11: ours = 0e0, reference = 1.209122e3, relative error = 46.640308 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 11: ours = 0e0, reference = 1.46374e3, relative error = 56.461866 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 11: ours = 0e0, reference = -6.829129e1, relative error = 2.634248 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 11: ours = 0e0, reference = 7.255758e2, relative error = 27.988142 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 12: ours = 2.968407e-2, reference = 3e0, relative error = 0.114576 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 12: ours = -5.248289e-3, reference = 2.59244e3, relative error = 100.000202 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 12: ours = 6.743511e-3, reference = 1.135701e2, relative error = 4.380559 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 12: ours = 0e0, reference = 1.209122e3, relative error = 46.640308 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 12: ours = 0e0, reference = 1.46374e3, relative error = 56.461866 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 12: ours = 0e0, reference = -6.829129e1, relative error = 2.634248 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 12: ours = 0e0, reference = 7.255758e2, relative error = 27.988142 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.1000000E+01`, line 13: ours = 4e0, reference = 1e0, relative error = 0.115721 %
- ... 90 further deviations

### tensor_ro_dry

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: unsupported nonlinear model for element 1: material 'RO': material 'RO' has no *ELASTIC definition

### tensor_ro_rotated

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: unsupported nonlinear model for element 1: material 'RO': material 'RO' has no *ELASTIC definition

### testmortar

fail
- block `DISP`, line 52: ours = -1.28593e-4, reference = -1.19069e-4, relative error = 2.665294 %
- block `DISP`, line 53: ours = -1.28593e-4, reference = -1.19069e-4, relative error = 2.665294 %
- block `DISP`, line 54: ours = -3.66858e-4, reference = -3.57334e-4, relative error = 2.665294 %
- block `DISP`, line 55: ours = -3.66858e-4, reference = -3.57334e-4, relative error = 2.665294 %
- block `DISP`, line 56: ours = -1.28593e-4, reference = -1.19069e-4, relative error = 2.665294 %
- block `DISP`, line 57: ours = -1.28593e-4, reference = -1.19069e-4, relative error = 2.665294 %
- block `DISP`, line 58: ours = -3.66858e-4, reference = -3.57334e-4, relative error = 2.665294 %
- block `DISP`, line 59: ours = -3.66858e-4, reference = -3.57334e-4, relative error = 2.665294 %

### thermomech2

fail
- block `size`, line 0: ours = 9.567e3, reference = 6.105e3, relative error = 56.707617 %

### thread

error: ccx-rs exceeded the per-case timeout of 1200 s

### transition

error: ccx-rs exited with exit status: 1: ccx-rs: error: solution failed: invalid *SENSITIVITY: no previous *STATIC step with results

### truss2

fail
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 10: ours = 3.325428e0, reference = 1.26278e4, relative error = 96.079888 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 10: ours = 7.620117e-2, reference = -1.919262e2, relative error = 1.461254 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 10: ours = -7.535941e-2, reference = -1.951361e2, relative error = 1.484530 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 10: ours = -8.510404e-3, reference = 2.745695e3, relative error = 20.896465 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 10: ours = -4.289962e-1, reference = 2.737987e3, relative error = 20.841002 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 10: ours = -7.513268e-2, reference = -7.906955e1, relative error = 0.601195 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 11: ours = 3.332084e0, reference = 1.313956e4, relative error = 99.974641 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 11: ours = 7.406732e-2, reference = 6.661171e2, relative error = 5.068990 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 11: ours = -7.410183e-2, reference = 6.659729e2, relative error = 5.069021 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 11: ours = -7.409394e-2, reference = -7.753637e1, relative error = 0.589535 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 12: ours = 3.33877e0, reference = 1.262166e4, relative error = 96.033058 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 12: ours = 7.200527e-2, reference = -1.919261e2, relative error = 1.461222 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 12: ours = -7.281348e-2, reference = -1.890044e2, relative error = 1.437884 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 12: ours = -8.273555e-3, reference = -2.745782e3, relative error = 20.896999 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 12: ours = 4.042435e-1, reference = -2.752302e3, relative error = 20.949760 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 12: ours = -7.303469e-2, reference = -7.600301e1, relative error = 0.577873 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 13: ours = 3.325455e0, reference = 1.204683e4, relative error = 91.658355 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 13: ours = 7.621252e-2, reference = -4.243131e2, relative error = 3.229859 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 13: ours = -7.534807e-2, reference = -3.887919e2, relative error = 2.958368 %
- block `stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time 0.2000000E+01`, line 13: ours = -4.244587e-1, reference = 2.738204e3, relative error = 20.842619 %
- ... 1190 further deviations

### uprofile

fail
- block `REAL PART IMAGINARY PART`, line 16: ours = 4.037866e6, reference = 3.93254e6, relative error = 0.234651 %
- block `REAL PART IMAGINARY PART`, line 18: ours = 1.192014e7, reference = 1.180994e7, relative error = 0.245510 %
- block `REAL PART IMAGINARY PART`, line 20: ours = 2.612141e7, reference = 2.607626e7, relative error = 0.100588 %
- block `REAL PART IMAGINARY PART`, line 21: ours = 3.649632e7, reference = 3.548886e7, relative error = 2.244474 %
- block `REAL PART IMAGINARY PART`, line 22: ours = 4.529589e7, reference = 4.488624e7, relative error = 0.912640 %
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 70: ours = 9.268113e-1, reference = 8.859642e-1, relative error = 4.085716 %
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 70: ours = 9.061856e-1, reference = 9.412542e-1, relative error = 3.507724 %
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 70: ours = 8.105245e-1, reference = 8.432914e-1, relative error = 3.277497 %
- block `X-COMPONENT Y-COMPONENT Z-COMPONENT X-ROTATION Y-ROTATION Z-ROTATION`, line 70: ours = 8.919653e-1, reference = 8.276305e-1, relative error = 6.435064 %
- block `DISP`, line 120: ours = -6.42004e-13, reference = -6.20867e-1, relative error = 1.452015 %
- block `DISP`, line 120: ours = 3.17785e-14, reference = -9.14766e-2, relative error = 0.213935 %
- block `DISP`, line 121: ours = -6.42004e-13, reference = -6.20866e-1, relative error = 1.452012 %
- block `DISP`, line 121: ours = 3.17785e-14, reference = -9.14766e-2, relative error = 0.213935 %
- block `DISP`, line 122: ours = -6.42004e-13, reference = -6.2403e-1, relative error = 1.459412 %
- block `DISP`, line 122: ours = 3.17785e-14, reference = 2.18179e-1, relative error = 0.510253 %
- block `DISP`, line 123: ours = -6.42004e-13, reference = -6.24031e-1, relative error = 1.459414 %
- block `DISP`, line 123: ours = 3.17785e-14, reference = 2.18179e-1, relative error = 0.510253 %
- block `DISP`, line 124: ours = -6.42004e-13, reference = -2.4754e0, relative error = 5.789191 %
- block `DISP`, line 124: ours = 3.17785e-14, reference = -1.82075e-1, relative error = 0.425817 %
- block `DISP`, line 125: ours = -6.42004e-13, reference = -2.4754e0, relative error = 5.789191 %
- ... 2399 further deviations

### userbeam3

missing reference

### zerocoeff

fail
- block `DISP`, line 37: ours = -4.06816e-7, reference = -3.04041e-7, relative error = 32.941761 %
- block `DISP`, line 37: ours = 2.79449e-7, reference = 2.13872e-7, relative error = 21.018943 %
- block `DISP`, line 37: ours = 5.29322e-8, reference = 3.4276e-8, relative error = 5.979743 %
- block `DISP`, line 38: ours = -4.06816e-7, reference = -2.99887e-7, relative error = 34.273214 %
- block `DISP`, line 38: ours = 2.79449e-7, reference = 2.22199e-7, relative error = 18.349947 %
- block `DISP`, line 38: ours = 5.29322e-8, reference = 2.23313e-8, relative error = 9.808295 %
- block `DISP`, line 39: ours = -4.06816e-7, reference = -3.07837e-7, relative error = 31.725055 %
- block `DISP`, line 39: ours = 2.79449e-7, reference = 2.06275e-7, relative error = 23.453957 %
- block `DISP`, line 39: ours = 5.29322e-8, reference = 4.50772e-8, relative error = 2.517709 %
- block `DISP`, line 40: ours = -4.06816e-7, reference = -3.1199e-7, relative error = 30.393923 %
- block `DISP`, line 40: ours = 2.79449e-7, reference = 1.97948e-7, relative error = 26.122953 %
- block `DISP`, line 40: ours = 5.29322e-8, reference = 5.70219e-8, relative error = 1.310843 %

### zerovel

fail
- block `VELO`, line 37: ours = 9.96192e-2, reference = 9.99998e-2, relative error = 0.380600 %
- block `VELO`, line 38: ours = 1.00381e-1, reference = 1e-1, relative error = 0.381000 %
