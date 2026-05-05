*** Installation notes for MPC from Git source (Tested with Ubuntu 14.04 LTS, OpenFoam 2.3.x) ***

*** NOTE: It is assumed OpenFoam is propely installed on the system ***
*** Building the MPC code will use the same setup and compile options as OpenFoam ***

1. Add to ~/.bashrc:
#MPC settings
export MPC_INSTALL_DIR=$HOME/mpc
source $MPC_INSTALL_DIR/etc/bashrc

2. Resource:
. ~/.bashrc

3. Clone the repository (in this case in the home folder):
cd ~
git clone https://<username>@bitbucket.org/TUeSMM/mpc.git 
cd ~/mpc
./Allwmake

hello
