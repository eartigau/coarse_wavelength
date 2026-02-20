import numpy as np
from astropy.io import fits
from astropy.table import Table

def loco2mask(loco_file,outname = 'mask.fits'):

    xoffset = 4

    loco,hdr = fits.getdata(loco_file,header=True)
    loco = loco + xoffset
    width = 15

    xpix = np.arange(4096)
    xpix = np.repeat(xpix, 4096).reshape(4096, 4096)

    mask = np.zeros((4096,4096),dtype=int)
    for i in range(len(loco)):
        print('\tProcessing order {0}/{1}'.format(i+1,len(loco)))
        # see if it falls in the authorized pixel range
        if True:#(np.max(xpix)>x1)*(np.max(xpix)<x2):
            # find pixels that are in the range expected

            # loco[i] is 4088 but we want to mask 4096 pixels
            # we pad 4 at the start and end
            loco_pad = np.pad(loco[i], 4, mode='edge')



            # add this to the mask
            mask += np.abs(xpix-loco_pad)<width/2.0

    # save mask, be sure that the filename includes .fits as an extension
    if '.fits' not in outname:
        outname = outname+'.fits'

    print('\tWe write "{0}"\n'.format(outname))
    fits.writeto(outname,mask, hdr, overwrite = True)

if '__main__' in __name__:
    # Sample demo lines, to be deleted
    
    # APERO file use to create the mask
    from pathlib import Path
    p = Path("/Users/eartigau/spip/")
    from os.path import join
    loco1  = join(p,"25D0A0B2E6f_pp_loco_AB.fits") #'NIRPS_GEN_ORDERDEF253_000F1T5_pp_loco_A.fits'
    loco2mask(loco1,outname = 'SPIP_mask_AB.fits')
    
    #loco2  = join(p,"173AACC60Af_pp_loco_C.fits") #'NIRPS_GEN_ORDERDEF253_000F1T5_pp_loco_A.fits'
    #loco2mask(loco2,outname = 'SPIP_mask_C.fits')

