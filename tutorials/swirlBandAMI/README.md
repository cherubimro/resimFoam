# swirlBandAMI — TSG cylindrical-window campaign (GPLv3)

Application layer over resimFoam for the Timisoara Swirl Generator: window
definitions (cylinder region), mode-2/mode-3 re-simulation templates with k/omega
(SST-SAS), Bosioc/Petit/Bergman validation kit (LDV data + scripts from the
validated source case), quantization campaign plan, and the end-to-end Runbook.
No solver code here — resimFoam provides everything (its cylinder support is
core). Status: templates+kit complete; awaits the running TSG source extraction
for first execution (see Runbook §1 status note). Imported from the
resimFoamSwirl companion package. The underlying machine is the OpenFOAM
Sig Turbomachinery *Timisoara Swirl Generator* case:
<https://openfoamwiki.net/index.php/Sig_Turbomachinery_/_Timisoara_Swirl_Generator>;
formally: Petit, Bosioc, Nilsson, Muntean and Susan-Resiga, *Unsteady
Simulation of the Flow in a Swirl Generator Using OpenFOAM*, Int. J. of
Fluid Machinery and Systems 4(1):199-207, 2011,
<https://doi.org/10.5293/IJFMS.2011.4.1.199>.
