"""
Cherenkov light production model for cosmic ray nuclei.

This script calculates the theoretical number of visible Cherenkov photons
produced by charged cosmic ray nuclei traversing a simplified human eye model
using the Frank–Tamm formula. The calculated photon yields are subsequently
combined (convolved) with measured AMS-02 cosmic ray energy spectra to estimate
the contribution of different elements to astronaut light flashes.

Main assumptions
----------------
- The eye is approximated as a homogeneous water sphere.
- Water refractive index is assumed to be n = 1.35.
- Visible Cherenkov photons are integrated over the wavelength range
  380–700 nm.
- The average particle track length inside the eye corresponds to the
  mean chord length through a sphere (4R/3).
- Cosmic ray spectra measured by AMS-02 are used for the convolution.
- Geant4-derived Ricco threshold yields are used to estimate detectable
  light flashes.

Outputs
-------
- Plateau parameters of the theoretical Frank–Tamm yield.
- Statistics for individual elements.
- Figure showing the predicted light flash production rate as a function
  of kinetic energy.
"""

import csv
import math
import matplotlib.pyplot as plt

# Root directory containing all input data files.
path = 'data/'

# Table containing element names, atomic masses and nuclear charges.
s = path + 'elements_1_to_30.csv'

n1 = 0
element_name = []
element_atomic_number = []
element_nucleus_charge = []

# Read basic properties of chemical elements.
#
# Columns:
#   element name
#   atomic mass (in proton masses)
#   nuclear charge Z
with open(s, mode='r') as file:
    csvFile = csv.reader(file)
    for lines in csvFile:
        if n1 > 0:
            element_name.append(lines[0])
            element_atomic_number.append(float(lines[1]))
            element_nucleus_charge.append(int(lines[2]))
        n1 += 1


###############################################################################
# Physical constants
###############################################################################

# Refractive index of water.
#
# Geant4 optical properties use values approximately between 1.34 and 1.36
# across the visible wavelength range. A representative value of 1.35 is used.
n = 1.35

# Vacuum permeability [H m^-1].
mu_vacum = 1.256637061e-6

# Speed of light in vacuum [m s^-1].
c = 299792458

# NOTE:  !!! DORIESIT
# Earlier versions incorrectly used c/n here. Since the refractive index is
# already included in the Frank–Tamm factor, the vacuum speed of light is used.
vc = c

# Elementary charge [C].
q = 1.60217663e-19


# Photon energy relation:
#
#       E = hc / λ
#
# where λ is expressed in nanometres.
#
# hc_per_nm therefore represents the quantity h·c for λ = 1 nm.
hc_per_nm = 6.6261e-34 * c / 1e-9


###############################################################################
# Helper functions
###############################################################################

def omega(v, lambda1):
    """
    Calculate the angular frequency corresponding to a wavelength.

    Parameters
    ----------
    v : float
        Speed of light used in the conversion [m s^-1].
    lambda1 : float
        Wavelength [nm].

    Returns
    -------
    float
        Angular frequency ω [rad s^-1].
    """
    angular_frequency = 2.0 * math.pi * v / (lambda1 * 1e-9)
    return angular_frequency


def velocity(Tkin, T0):
    """
    Calculate relativistic particle velocity.

    Parameters
    ----------
    Tkin : float
        Kinetic energy [J].

    T0 : float
        Particle rest energy mc² [J].

    Returns
    -------
    float
        Relativistic particle velocity [m s^-1].
    """
    tem = T0 / (Tkin + T0)
    tem = tem * tem
    tem = 1.0 - tem
    tem = math.sqrt(tem)

    v = c * tem

    return v


def Tkin_limit(T0):
    """
    Calculate the Cherenkov threshold kinetic energy.

    The threshold corresponds to β = 1/n.

    Parameters
    ----------
    T0 : float
        Particle rest energy mc² [J].

    Returns
    -------
    float
        Threshold kinetic energy [J].
    """
    Tkin_limit = math.sqrt((T0 * T0) / (1.0 - ((1.0 / n) * (1.0 / n)))) - T0
    return Tkin_limit


###############################################################################
# Input data files
###############################################################################

# AMS-02 differential kinetic-energy spectra.
#
# These spectra are later convolved with the theoretical Frank–Tamm photon
# yields to estimate the expected production rate of detectable light flashes.

spectra = [''] * 8

spectra[0] = path + 'Physics_Reports_2021/p_T5_AMS_rev_000.csv'
spectra[1] = path + 'Physics_Reports_2021/He_T7_AMS_rev_000_He.csv'
spectra[2] = path + 'Physics_Reports_2021/Li_T13_AMS_rev_000_Li.csv'
spectra[3] = path + 'Physics_Reports_2021/Be_T14_AMS_rev_000_Be.csv'
spectra[4] = path + 'Physics_Reports_2021/B_T15_AMS_rev_000_B.csv'
spectra[5] = path + 'Physics_Reports_2021/C_T8_AMS_rev_000_C.csv'
spectra[6] = path + 'Physics_Reports_2021/N_T22_AMS_rev_000_N.csv'
spectra[7] = path + 'Physics_Reports_2021/O_T9_AMS_rev_000_O.csv'


# Geant4-derived Ricco threshold yields.
#
# These datasets contain the probability that a primary particle of a given
# kinetic energy produces at least the minimum number of Cherenkov photons
# required to satisfy the Ricco detection criterion.
# Based on Hecht, Shlaer \& Pirenne, 1942 article at least 5 – 14 photons 
# must be absorbed by closely spaced rods within a small retinal area 
# containing roughly 500 rods for creating a visual sensation. 
# Limit 5 is used in this version.

ricco = [''] * 8

ricco[0] = path + 'Ricco_Geant4_yields.ver_8_7/Ricco_p_Geant4_1e4_rebin.csv'
ricco[1] = path + 'Ricco_Geant4_yields.ver_8_7/Ricco_He_Geant4_1e3_rebin.csv'
ricco[2] = path + 'Ricco_Geant4_yields.ver_8_7/Ricco_Lithium_Geant4_1e3_rebin.csv'
ricco[3] = path + 'Ricco_Geant4_yields.ver_8_7/Ricco_Berillium_Geant4_1e3_rebin.csv'
ricco[4] = path + 'Ricco_Geant4_yields.ver_8_7/Ricco_Boron_Geant4_1e3_rebin.csv'
ricco[5] = path + 'Ricco_Geant4_yields.ver_8_7/Ricco_Carbon_Geant4_1e3_rebin.csv'
ricco[6] = path + 'Ricco_Geant4_yields.ver_8_7/Ricco_Nitrogen_Geant4_1e3_rebin.csv'
ricco[7] = path + 'Ricco_Geant4_yields.ver_8_7/Ricco_Oxygen_Geant4_1e3_rebin.csv'


###############################################################################
# Output files
###############################################################################

# File containing the Cherenkov threshold, beginning of the saturation
# ("plateau") region and the corresponding photon yields for each element.
f = open('start_of_plateau_elements_1_30.csv', "w")
s = ('element_name,element_atomic_number,element_nucleus_charge,'
     'Tkin_mimit,Tkin_of_plateau_start,'
     'start_of_plateau_no_photons,plateau_no_photons\n')
f.write(s)

# Summary statistics for the convolution of the theoretical yield with the
# measured AMS-02 cosmic-ray spectra.
f_sta = open('statistics_elements_1_8_realistic.csv', "w")
s_sta = ('element_name,energy_max,suma_yield_per_minute,'
         'suma_spectrum_per_minute,'
         'suma_spectrum_per_minute_Ricco,'
         'suma_yield/suma_spectrum\n')
f_sta.write(s_sta)

# Prepare figure for plotting the final light-flash production spectra.
fig = plt.figure(figsize=(5.2, 4), dpi=300)


###############################################################################
# Main calculation loop
###############################################################################
#
# Calculate the theoretical Cherenkov photon yield separately for each
# cosmic ray element (H–O).
#
# For every element the following steps are performed:
#
#   1. Determine particle properties (mass and nuclear charge).
#   2. Calculate the Frank–Tamm Cherenkov photon yield as a function of
#      kinetic energy.
#   3. Determine the beginning of the saturation (plateau) region.
#   4. Read the corresponding AMS-02 energy spectrum.
#   5. Convolve the theoretical yield with the measured spectrum.
#

for ne in range(8):

    # Electric charge of the nucleus [C].
    q_element = element_nucleus_charge[ne] * 1.60217663e-19
    q2 = q_element * q_element

    # Rest mass of the nucleus [kg].
    #
    # Atomic masses are expressed approximately as multiples of the proton
    # mass, which is sufficient for the present calculations.
    m0 = element_atomic_number[ne] * 1.67262192e-27

    # Rest energy mc² [J].
    T0 = m0 * c * c

    # Constant factor of the Frank–Tamm equation that depends only on the
    # particle charge.
    C1 = mu_vacum * q_element * q_element

    # Wavelength integration step [m].
    dlambda = 1e-9

    # Cherenkov threshold kinetic energy.
    #
    # The threshold corresponds to β = 1/n and is converted to GeV for
    # easier interpretation.
    limit_Tkin = Tkin_limit(T0)
    limit_Tkin = limit_Tkin / (q * 1e9)

    energies = []
    cherenkov_photons = []

    print(element_name[ne],
          element_atomic_number[ne],
          element_nucleus_charge[ne])

    # Previous non-zero photon yield.
    #
    # Used to detect when the photon yield reaches the nearly constant
    # high energy plateau.
    integralp = 1.

    sum_Diff_integral = 0.
    n_Diff_integral = 0
    n_integral = 0

    ###########################################################################
    # Energy scan
    #
    # Calculate the Frank–Tamm photon yield from 0.01 GeV to 500 GeV
    # using a constant energy step of 0.01 GeV.
    ###########################################################################

    for j in range(1, 50000):

        # Kinetic energy in electronvolts.
        TkineV = 1e7 * j

        # Convert kinetic energy to joules.
        Tkin = TkineV * q

        # Relativistic particle velocity.
        v = velocity(Tkin, T0)

        beta = v / c

        # Total number of emitted visible Cherenkov photons.
        integral = 0

        # Frank–Tamm velocity-dependent factor.
        #
        # Below the Cherenkov threshold this quantity becomes negative,
        # producing zero visible photons after the subsequent test.
        factor = 1. - (1. / (beta * beta * n * n))

        #######################################################################
        # Integration over the visible wavelength interval.
        #
        # The photon yield is integrated numerically over wavelengths from
        # 380 nm to 700 nm using 1 nm bins.
        #######################################################################

        for i in range(320):

            lambda1 = i + 380
            af1 = omega(vc, lambda1)

            lambda1 = i + 381
            af2 = omega(vc, lambda1)

            # Frequency interval corresponding to a 1 nm wavelength bin.
            domega = af1 - af2

            # Energy of a photon with wavelength lambda1.
            photon_energy = hc_per_nm / lambda1

            # Numerical integration of the Frank–Tamm equation.
            #
            # Division by the photon energy converts the emitted energy into
            # the corresponding number of photons.
            integral = integral + (
                (factor * af1) * domega / photon_energy
            )

        # Apply the charge-dependent Frank–Tamm coefficient.
        integral = C1 * integral

        #######################################################################
        # Convert the yield per unit path length to the average particle
        # trajectory through the eye.
        #
        # The eye is approximated as a water sphere with radius 1.25 cm.
        # For isotropically incident particles the mean chord length through
        # a sphere equals 4R/3 = 1.667 cm (0.01667 m), which is used as the
        # effective particle path length.
        #
        # Division by 4π assumes isotropic emission over the full solid angle.
        #######################################################################

        integral = integral * 0.01667 / (4. * math.pi)

        #######################################################################
        # Below the Cherenkov threshold no visible photons are produced.
        #######################################################################

        if integral <= 0:

            energies.append(1e7 * j / 1e9)
            cherenkov_photons.append(0.)

        #######################################################################
        # Above threshold store the calculated photon yield.
        #######################################################################

        if integral > 0:

            n_integral += 1

            ###################################################################
            # Detect the beginning of the saturation (plateau) region.
            #
            # At sufficiently high particle energies β approaches 1 and the
            # Frank–Tamm yield becomes nearly independent of energy.
            #
            # The plateau start is identified when the relative change between
            # two consecutive energy bins becomes smaller than 0.0001%.
            ###################################################################

            temp = (1. - (integralp / integral)) * 100.

            if temp < 0.0001:

                sum_Diff_integral += temp
                n_Diff_integral += 1

                if n_Diff_integral < 2:

                    print(temp,
                          integral,
                          integralp,
                          TkineV / 1e9,
                          sum_Diff_integral)

                    s = (
                        str(element_name[ne]) + ','
                        + str(element_atomic_number[ne]) + ','
                        + str(element_nucleus_charge[ne]) + ','
                        + str(round(limit_Tkin, 3)) + ','
                        + str(round(TkineV / 1e9, 2)) + ','
                        + str(round(integral, 1))
                    )

            energies.append(1e7 * j / 1e9)
            cherenkov_photons.append(integral)

            # Store the current yield for comparison with the next energy bin.
            integralp = integral

        #######################################################################
        # Save the final plateau value for this element.
        #######################################################################

        if j > 49998:

            print(round(integral, 2))

            s = s + ',' + str(round(integral, 1)) + '\n'

            f.write(s)

    print(energies)



    ###########################################################################
    # Read AMS-02 differential energy spectrum
    #
    # The spectrum is rebinned onto the same 0.01 GeV energy grid used for the
    # theoretical Frank–Tamm calculations. This allows direct multiplication
    # (convolution) of the particle flux with the calculated Cherenkov photon
    # yield.
    ###########################################################################

    spectrum_Tkin = []
    spectrum_flux = []

    # Initialise the spectrum arrays with zero flux.
    for m1 in range(1, 50000):
        spectrum_Tkin.append(1e7 * m1 / 1e9)
        spectrum_flux.append(0)

    print('1 ', len(spectrum_flux))

    m2 = 0

    with open(spectra[ne], mode='r') as spectra_file:
        csvFileSpectrum = csv.reader(spectra_file)

        for lines in csvFileSpectrum:

            # Particle kinetic energy [GeV].
            TkinGeV = float(lines[0])

            # Convert the energy to the corresponding 0.01 GeV array index.
            item = int(round(TkinGeV * 100., 0))

            if item < 50000 - 1:

                # Differential particle flux.
                #
                # The original AMS-02 spectra are given per m².
                # Division by 10000 converts the flux to cm² to match the eye
                # geometry used later in the calculation.
                spectrum_flux[item] = float(lines[1]) / 10000.

    print('2 ', len(cherenkov_photons))
    print('3 ', len(spectrum_flux))


    ###########################################################################
    # Read Geant4 Ricco-threshold yields
    #
    # These files contain the expected number (or probability) of detectable
    # light flashes obtained from Geant4 simulations after applying the
    # Ricco detection criterion.
    ###########################################################################

    Ricco_Tkin = []
    Ricco_yield = []

    for m1 in range(1, 50000):
        Ricco_Tkin.append(1e7 * m1 / 1e9)
        Ricco_yield.append(0)

    m2 = 0

    with open(ricco[ne], mode='r') as ricco_file:

        csvFileRicco = csv.reader(ricco_file)

        for lines in csvFileRicco:

            TkinGeV = float(lines[0])

            item = int(round(TkinGeV * 100., 0))

            if item < 50000 - 1:

                Ricco_yield[item] = float(lines[1])

    ###########################################################################
    # Extrapolate the Geant4 results above the highest simulated energy.
    #
    # Geant4 simulations were performed up to approximately 50 GeV.
    # At higher energies the Cherenkov yield is already in the saturation
    # (plateau) region, therefore the final simulated value is assumed to
    # remain constant up to 500 GeV.
    ###########################################################################

    for ir in range(5000, len(Ricco_yield)):
        Ricco_yield[ir] = Ricco_yield[4999]

    print('Ricco yiel 4999 5000 6000 :: ',
          Ricco_yield[4999],
          Ricco_yield[5000],
          Ricco_yield[6000])


    ###########################################################################
    # Convolution of the theoretical yield with the AMS-02 spectrum
    #
    # The following arrays represent:
    #
    #   energy_GeV
    #       Common energy grid.
    #
    #   yield_per_0_01GeV
    #       Frank–Tamm photon production weighted by the measured
    #       differential cosmic-ray spectrum.
    #
    #   n_of_LF_per_0_01GeV
    #       Expected number of detectable light flashes after applying
    #       the Geant4 Ricco threshold.
    ###########################################################################

    energy_GeV = [0] * len(energies)
    yield_per_0_01GeV = [0] * len(energies)
    n_of_LF_per_0_01GeV = [0] * len(energies)

    # Integrated quantities.
    suma_yield = 0
    suma_spectrum = 0
    suma_spectrum_Ricco = 0

    # Energy corresponding to the maximum contribution.
    energy_max = 0
    yield_max = 0

    for n1 in range(len(energies)):

        energy_GeV[n1] = energies[n1]

        #######################################################################
        # Frank–Tamm yield weighted by the measured cosmic-ray intensity.
        #
        # This quantity indicates which primary energies contribute most
        # strongly to the total Cherenkov photon production.
        #######################################################################

        yield_per_0_01GeV[n1] = (
            cherenkov_photons[n1] *
            spectrum_flux[n1]
        )

        # Determine the energy corresponding to the maximum contribution.
        if yield_per_0_01GeV[n1] > yield_max:

            energy_max = energy_GeV[n1]
            yield_max = yield_per_0_01GeV[n1]

        #######################################################################
        # Integrate over the complete energy range.
        #
        # Multiplication factors:
        #
        #   0.01
        #       Width of one energy bin [GeV].
        #
        #   19.6
        #       Surface area of the eye model [cm²].
        #
        #   60
        #       Convert from seconds to minutes.
        #
        #   0.667
        #       Fraction of the retinal surface covered by rods (photosensitive area).
        #
        #   2π
        #       Particles are assumed to arrive from one hemisphere.
        #######################################################################

        suma_yield += (
            yield_per_0_01GeV[n1]
            * 0.01
            * 19.6
            * 60.
            * 0.667
            * 2
            * 3.14159
        )

        # Total number of primary particles crossing the eye.
        suma_spectrum += (
            spectrum_flux[n1]
            * 0.01
            * 19.6
            * 60.
            * 0.667
            * 2
            * 3.14159
        )

        # Expected detectable light-flash rate using the Geant4 Ricco model.
        suma_spectrum_Ricco += (
            spectrum_flux[n1]
            * Ricco_yield[n1]
            * 0.01
            * 19.6
            * 60.
            * 0.667
            * 2
            * 3.14159
        )

        # Contribution of this energy bin to the total light-flash rate.
        n_of_LF_per_0_01GeV[n1] = (
            spectrum_flux[n1]
            * Ricco_yield[n1]
            * 0.01
            * 19.6
            * 60.
            * 0.667
            * 2
            * 3.14159
        )


    ###########################################################################
    # Print and save summary statistics for the current element.
    ###########################################################################

    print('!!!!!',
          element_name[ne],
          ',',
          suma_yield,
          ',',
          suma_spectrum,
          ',',
          suma_yield / suma_spectrum)

    s_sta = (
        str(element_name[ne]) + ','
        + str(round(energy_max, 2)) + ','
        + str(round(suma_yield, 1)) + ','
        + str(round(suma_spectrum, 1)) + ','
        + str(suma_spectrum_Ricco) + ','
        + str(round(suma_yield / suma_spectrum, 1))
        + '\n'
    )

    f_sta.write(s_sta)



    ###########################################################################
    # Print the first 100 values of the rebinned AMS-02 spectrum.
    #
    # This diagnostic output is useful for verifying that the theoretical
    # energy grid and the experimental spectrum have been aligned correctly.
    ###########################################################################

    for ijk in range(100):
        print(energy_GeV[ijk],
              spectrum_Tkin[ijk],
              spectrum_flux[ijk])

    ###########################################################################
    # Plot the predicted light-flash production spectrum.
    #
    # The plotted quantity represents the expected number of detectable light
    # flashes produced within each 0.01 GeV kinetic-energy interval after
    # applying the Geant4 Ricco detection criterion.
    ###########################################################################

    plt.xscale("log")
    plt.yscale("log")

    # Display the kinetic-energy range used in the calculations.
    plt.xlim(0.9, 500)

    # Display the expected light-flash production rate.
    plt.ylim(0.00001, 1e-2)

    # Plot one curve for the current chemical element.
    plt.plot(energy_GeV, n_of_LF_per_0_01GeV)

    # The maximum contribution can be highlighted if desired.
    # plt.scatter(energy_max, yield_max, label='_nolegend_')

    plt.xlabel('Kinetic energy [GeV]')
    plt.ylabel('Number of light flashes per 0.01 GeV')
    plt.title('Activation limit 5 photons')

    ###########################################################################
    # Clear temporary arrays before processing the next element.
    #
    # This keeps memory usage low when looping over all chemical elements.
    ###########################################################################

    spectrum_Tkin.clear()
    spectrum_flux.clear()
    Ricco_Tkin.clear()
    Ricco_yield.clear()

    energy_GeV.clear()
    yield_per_0_01GeV.clear()

    energies.clear()
    cherenkov_photons.clear()


###############################################################################
# Figure legend
###############################################################################

# Create a legend identifying the curves corresponding to the individual
# chemical elements (Frank–Tamm calculations).

p_Tkin = [0] * 2
p_nCh = [0] * 2

legend1 = plt.legend(
    element_name,
    title='Frank-Tamm formula',
    loc='upper right',
    fontsize=5.5
)

