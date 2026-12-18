# Deianira
Deianira is an attempt to generalise the "post-reduction" bits of MEGARA, so that it that works for all HERCULES data.

## Usage of Deianira

MEGARA must be used for wavelength alignment using white and thorium calibration files. 

The output files of MEGARA are input into Deianira as `.mat`.

`Deianira.py` is the main run file for this program. In the `run_deianira` function the variables `raw_data`, `reduced_data` and `post_reduced_data` must be changed to work for your system directory. At the bottom of the script is the commands that run the function. You must input the star names in order for it to run.

By default the step for the wavelength vector is set to be `0.01025` which is for a spectral resolution of `42,000` (fibre 1). If you have higher resolution spectra this number can be changed in the `vector.py` file. The variable `delta_wave` can be set to `0.0017` for a spectral resolution of `82,000` (fibre 3). In `continnum.py` the `from_resolution` variable must also be changed if you wish a higher resolution spectra.

Make sure Fits_extension_edit.py and Barycentric_correction_iSpec.py are in the same folder. In Fits_extension_edit, replace the variable `reduced_data` with a string of the folder your .mat files from MEGARA are in. Replace `post_reduced_data` with a string of where you want to save the new .fits.


## Using git functionality
If you want to edit the functionality of the code, make a new branch.
This can be done by clicking on the branch overview on the bottom left of VSCode, or by typing
```
git checkout branch-name
```
into the terminal, inside the repo folder.

To update the branches your VSCode can access, type
```
git fetch
```
into the terminal.

To delete a branch locally that has been deleted on the server, do the following:
```
CTRL+SHIFT+P
Git: Delete branch
```
select the branch to delete, and it will be deleted locally.
To delete a branch remotely, do this on the eng-git website (here).

## Installation

Built to run with iSpec. Must have all libraries installed for functionallity. 


## Authors and acknowledgment

- Quin Aicken Davies - School of Physical and Chemical Sciences, University of Canterbury, New Zealand.
- Ethan Bull - School of Physical and Chemical Sciences, University of Canterbury, New Zealand.
- Heather Sinclair-Wentworth  - School of Physical and Chemical Sciences, University of Canterbury, New Zealand.

## License

If using please link the github.

