#include "mex.h"
#include "matrix.h"
#include <string.h> 
/*
 * img = das_mex(dataA, idx, win)
 *
 * Inputs:
 *   dataA : single complex [nsamp x nch x nang] (analytic signal)
 *   idx   : uint32        [nz x nx x nch x nang] (1-based sample indices)
 *   win   : logical       [nz x nx x nch x nang] (final mask: aperture & valid)
 *
 * Output:
 *   img   : single complex [nz x nx]
 *
 * Semantics:
 *   For each angle 'a':
 *     acc(z,x) = sum_over_ch{ win(z,x,ch,a) * dataA( idx(z,x,ch,a), ch, a ) }
 *     cnt(z,x) = sum_over_ch{ win(z,x,ch,a) }
 *     bf(z,x,a) = (cnt>0) ? acc(z,x)/cnt(z,x) : 0
 *   img(z,x) = sum_over_angles{ bf(z,x,a) }   // coherent sum across angles
 *
 * Notes:
 * - R2018a interleaved complex API
 * - Minimal bounds checks (assumes prevalidated win/idx)
 */

static void die(const char* id, const char* msg) {
    mexErrMsgIdAndTxt(id, "%s", msg);
}

void mexFunction(int nlhs, mxArray *plhs[],
                 int nrhs, const mxArray *prhs[])
{
    if (nrhs != 3) die("das_sum_mex:nrhs", "Need 3 inputs: dataA, idx, win");
    if (nlhs > 1)  die("das_sum_mex:nlhs", "One output only: img");

    const mxArray *dataA_mx = prhs[0];
    const mxArray *idx_mx   = prhs[1];
    const mxArray *win_mx   = prhs[2];

    /* ---- Type checks ---- */
    if (!mxIsSingle(dataA_mx) || !mxIsComplex(dataA_mx))
        die("das_sum_mex:dataA", "dataA must be single complex [ns x nc x na].");
    if (!mxIsUint32(idx_mx))
        die("das_sum_mex:idx",   "idx must be uint32 [nz x nx x nc x na].");
    if (!mxIsLogical(win_mx))
        die("das_sum_mex:win",   "win must be logical [nz x nx x nc x na].");

    /* ---- Sizes ---- */
    const mwSize *Adims = mxGetDimensions(dataA_mx);
    int Ad = mxGetNumberOfDimensions(dataA_mx);
    if (Ad < 3) die("das_sum_mex:dataA", "dataA must be 3-D.");

    mwSize nsamp = Adims[0];
    mwSize nch   = Adims[1];
    mwSize nang  = Adims[2];

    const mwSize *Idims = mxGetDimensions(idx_mx);
    int Id = mxGetNumberOfDimensions(idx_mx);
    if (Id < 4) die("das_sum_mex:idx", "idx must be 4-D.");

    mwSize nz = Idims[0];
    mwSize nx = Idims[1];
    mwSize nch_i = Idims[2];
    mwSize nang_i= Idims[3];

    if (nch != nch_i || nang != nang_i)
        die("das_sum_mex:shape","Inconsistent nch/nang between dataA and idx/win.");

    const mwSize *Wdims = mxGetDimensions(win_mx);
    if (mxGetNumberOfDimensions(win_mx) < 4 ||
        Wdims[0]!=nz || Wdims[1]!=nx || Wdims[2]!=nch || Wdims[3]!=nang)
        die("das_sum_mex:winshape", "win shape mismatch.");

    mwSize npix = nz * nx;

    /* ---- Pointers ---- */
    const mxComplexSingle *A = mxGetComplexSingles(dataA_mx);  /* [nsamp x nch x nang] */
    const uint32_T *I = (const uint32_T*) mxGetData(idx_mx);   /* [nz x nx x nch x nang] */
    const mxLogical *W = (const mxLogical*) mxGetData(win_mx); /* [nz x nx x nch x nang] */

    /* ---- Output: img [nz x nx] single complex ---- */
    mwSize Odims[2] = { nz, nx };
    plhs[0] = mxCreateNumericArray(2, Odims, mxSINGLE_CLASS, mxCOMPLEX);
    mxComplexSingle *IMG = mxGetComplexSingles(plhs[0]);

    /* ---- Temp buffers per angle ---- */
    mxComplexSingle *ACC = (mxComplexSingle*) mxCalloc(npix, sizeof(mxComplexSingle));
    float *CNT = (float*) mxCalloc(npix, sizeof(float));
    if (!ACC || !CNT) die("das_sum_mex:alloc","Allocation failed.");

    /* ---- Strides (column-major) ----
     * dataA: [nsamp (fast) , nch , nang]
     * idx/win: [nz (fast), nx, nch, nang]
     */
    mwSize stride_A_ch   = nsamp;
    mwSize stride_A_ang  = nsamp * nch;

    mwSize stride_I_x    = nz;
    mwSize stride_I_ch   = nz * nx;
    mwSize stride_I_ang  = nz * nx * nch;

    /* ---- Main loops: angle -> channel -> pixels ---- */
    for (mwSize a = 0; a < nang; ++a) {
        /* zero ACC, CNT */
        memset(ACC, 0, npix * sizeof(*ACC));
        memset(CNT, 0, npix * sizeof(*CNT));
        const mwSize base_A_ang = a * stride_A_ang;
        const mwSize base_I_ang = a * stride_I_ang;

        for (mwSize ch = 0; ch < nch; ++ch) {
            const mwSize base_A = base_A_ang + ch * stride_A_ch;   /* A(:,ch,a) */
            const mwSize base_I = base_I_ang + ch * stride_I_ch;   /* I/W(:,:,ch,a) */

            const mxComplexSingle *A_sig = A + base_A;
            const uint32_T *I_slice = I + base_I;
            const mxLogical *W_slice = W + base_I;

            /* Iterate all pixels (linear in [nz x nx]) */
            for (mwSize p = 0; p < npix; ++p) {
            const uint8_T m = (uint8_T)W_slice[p];          /* 0 or 1 */
            const uint32_T k = I_slice[p];                  /* 1..nsamp (assumed valid) */
            /* 若你更稳妥，可保留一次性断言，开发期开、发布关：
               if (k==0 || k>nsamp) continue; */
            const mxComplexSingle s = A_sig[k-1];           /* 1-based -> 0-based */
            ACC[p].real += m * s.real;
            ACC[p].imag += m * s.imag;
            CNT[p]      += (float)m;
        }
        }

        /* Normalize this angle and accumulate to IMG (coherent sum over angles) */
        for (mwSize p = 0; p < npix; ++p) {
            if (CNT[p] > 0.0f) {
                ACC[p].real /= CNT[p];
                ACC[p].imag /= CNT[p];
            }
            IMG[p].real += ACC[p].real;
            IMG[p].imag += ACC[p].imag;
        }
    }

    mxFree(ACC);
    mxFree(CNT);
}