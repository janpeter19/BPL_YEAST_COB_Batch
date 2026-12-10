# Setup application functions BPL_YEAST_COB_batch, dependent on previous import of functions from fmu_explore
# Author: Jan Peter Axelsson
# ------------------------------------------------------------------------------------------------------------------
# 2026-08-24 - Created from earlier work started 2022-11-21
# 2026-09-26 - Brought in matplotlib.pylot since used here and also numpy
# 2026-09-26 - Change indentaiton from 3 spaces to 4 using black
# 2026-10-24 - Added clean-up section at the end
# 2026-11-26 - Change from pyfmi to oms-handling
# 2026-12-10 - Change to time_discrete_states
# ------------------------------------------------------------------------------------------------------------------

# --------------------------------------------------------------------------------------------------
#  Framework
# --------------------------------------------------------------------------------------------------

import numpy as np
import scipy.io
import matplotlib.pyplot as plt

# --------------------------------------------------------------------------------------------------
#  Specific application functions: newplot(), describe()
# --------------------------------------------------------------------------------------------------


def newplot(title="Batch cultivation", plotType="TimeSeries"):
    """Standard plot window
    title = ''"""

    # Reset pens
    resetPen()

    # Plot diagram
    if plotType == "TimeSeries":

        ax1 = plt.subplot(3, 1, 1)
        ax2 = plt.subplot(3, 1, 2)
        ax3 = plt.subplot(3, 1, 3)

        ax.clear()
        ax.append(ax1)
        ax.append(ax2)
        ax.append(ax3)

        ax[0].set_title(title)
        ax[0].grid()
        ax[0].set_ylabel("G [g/L]")

        ax[1].grid()
        ax[1].set_ylabel("E [1/h]")

        ax[2].grid()
        ax[2].set_ylabel("X [g/L]")
        ax[2].set_xlabel("Time [h]")

        diagrams.clear()
        diagrams.append(
            "ax[0].plot(t,sim_res['Batch.bioreactor.c[2]'], label='G', color='b', linestyle=linetype)"
        )
        diagrams.append(
            "ax[1].plot(t,sim_res['Batch.bioreactor.c[3]'], label='E', color='b', linestyle=linetype)"
        )
        diagrams.append(
            "ax[2].plot(t,sim_res['Batch.bioreactor.c[1]'], label='X', color='b', linestyle=linetype)"
        )

    elif plotType == "TimeSeries2":

        ax1 = plt.subplot(3, 1, 1)
        ax2 = plt.subplot(3, 1, 2)
        ax3 = plt.subplot(3, 1, 3)

        ax.clear()
        ax.append(ax1)
        ax.append(ax2)
        ax.append(ax3)

        ax[0].set_title(title)
        ax[0].grid()
        ax[0].set_ylabel("X [g/L]")

        ax[1].grid()
        ax[1].set_ylabel("mu [1/h]")

        ax[2].grid()
        ax[2].set_ylabel("G, E [g/L]")
        ax[2].set_xlabel("Time [h]")

        diagrams.clear()
        diagrams.append(
            "ax[0].plot(t,sim_res['Batch.bioreactor.c[1]'], label='X', color='r', linestyle=linetype)"
        )
        diagrams.append(
            "ax[1].step(t,sim_res['Batch.bioreactor.culture.mu'], label='mu', color='r', linestyle=linetype)"
        )
        diagrams.append(
            "ax[2].plot(t,sim_res['Batch.bioreactor.c[2]'], label='G', color='b', linestyle=linetype)"
        )
        diagrams.append(
            "ax[2].plot(t,sim_res['Batch.bioreactor.c[3]'], label='E', color='g', linestyle=linetype)"
        )
        diagrams.append("ax[2].legend(['G','E'])")

    elif plotType == "Extended":

        # Transfer of argument to global variable
        plt.figure()
        ax11 = plt.subplot(2, 2, 1)
        ax12 = plt.subplot(2, 2, 2)
        ax21 = plt.subplot(2, 2, 3)
        ax22 = plt.subplot(2, 2, 4)

        ax11.set_title(title)
        ax11.grid()
        ax11.set_ylabel("G and E [g/L]")

        ax21.grid()
        ax21.set_ylabel("X [g/L]")
        ax21.set_xlabel("Time [h]")

        ax12.grid()
        ax12.set_ylabel("mu [1/h]")

        ax22.grid()
        ax22.set_ylabel("qO2 [mole/(g*h)]")
        ax22.set_xlabel("Time [h]")

        diagrams.clear()
        diagrams.append(
            "ax11.plot(t,sim_res['Batch.bioreactor.c[2]'], label='G', color='b', linestyle='-')"
        )
        diagrams.append(
            "ax11.plot(t,sim_res['Batch.bioreactor.c[3]'], label='E', color='r', linestyle='-')"
        )
        diagrams.append(
            "ax21.plot(t,sim_res['Batch.bioreactor.c[1]'], label='X', color='b', linestyle='-')"
        )
        diagrams.append(
            "ax12.plot(t,sim_res['Batch.bioreactor.culture.mu'], label='mu', color='b', linestyle='-')"
        )

        diagrams.append("ax22.plot(t,sim_res['Batch.bioreactor.culture.qO2'], 'b-')")

    elif diagram == "PhasePlane":
        plt.figure()
        ax1 = plt.subplot(1, 1, 1)

        ax1.set_title(title)
        ax1.grid()
        ax1.set_ylabel("G")
        ax1.set_xlabel("X")

    else:
        print("Plot window type not correct")


def describe(name, decimals=3):
    """Look up description of culture, media, as well as parameters and variables in the model code"""

    if name == "culture":
        print("Saccharomyces cerevisae - default parameters for strain H1022")

    elif name in ["parts"]:
        describe_parts()

    elif name in ["MSL"]:
        describe_MSL()

    else:
        describe_general(name, decimals)


# --------------------------------------------------------------------------------------------------
#  Startup
# --------------------------------------------------------------------------------------------------

FMU_explore_info()


#------------------------------------------------------------------------------------------------------------------
#  Clean-up
#------------------------------------------------------------------------------------------------------------------

del parValue, parLocation, parCheck
del fmu_model, fmu_process_diagram, component_list_minimum
del MSL_usage, MSL_version, BPL_version
del options, simulationTime, time_discrete_states
del flag_type, flag_vendor
del lines
