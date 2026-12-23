/*
   This code is a modified version of an algorithm
   forming part of the software program Finite
   Element Method Magnetics (FEMM), authored by
   David Meeker. The original software code is
   subject to the Aladdin Free Public Licence
   version 8, November 18, 1999. For more information
   on FEMM see www.femm.info. This modified version
   is not endorsed in any way by the original
   authors of FEMM.

   This software has been modified to use the C++
   standard template libraries and remove all Microsoft (TM)
   MFC dependent code to allow easier reuse across
   multiple operating system platforms.

   Date Modified: 2011 - 11 - 10
   By: Richard Crozier
   Contact: richard.crozier@yahoo.co.uk
*/

#include "femmcomplex.h"
#include "spars.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <utility>

using std::swap;

#define KLUDGE


CEntry::CEntry()
{
    next=NULL;
    x=0;
    c=0;
}

CBigLinProb::CBigLinProb()
{
    n=0;
    // Best guess for relaxation parameter
    Lambda = 1.5;
}

CBigLinProb::~CBigLinProb()
{
    if (n==0) return;

    int i;
    CEntry *uo,*ui;

    free(b);
    free(P);
    free(R);
    free(V);
    free(U);
    free(Z);

    for(i=0; i<n; i++)
    {
        ui=M[i];
        do
        {
            uo=ui;
            ui=uo->next;
            delete uo;
        }
        while(ui!=NULL);
    }

    free(M);
    free(Q);
    n = 0;
}

int CBigLinProb::Create(int d, int bw)
{
    int i;

    bdw=bw;
    b=(double *)calloc(d,sizeof(double));
    V=(double *)calloc(d,sizeof(double));
    P=(double *)calloc(d,sizeof(double));
    R=(double *)calloc(d,sizeof(double));
    U=(double *)calloc(d,sizeof(double));
    Z=(double *)calloc(d,sizeof(double));

    M=(CEntry **)calloc(d,sizeof(CEntry *));
    n=d;

    for(i=0; i<d; i++)
    {
        M[i] = new CEntry;
        M[i]->c = i;
    }
    Q = (int *)  calloc(d,sizeof(int));

    return 1;
}

void CBigLinProb::Put(double v, int p, int q)
{
    CEntry *e,*l = NULL;

    if (q<p)
        swap(p,q);

    e = M[p];

    while ((e->c < q) && (e->next != NULL))
    {
        l = e;
        e = e->next;
    }

    if (e->c == q)
    {
        e->x = v;
        return;
    }

    CEntry *m = new CEntry;

    if ((e->next == NULL) && (q > e->c))
    {
        e->next = m;
        m->c = q;
        m->x = v;
    }
    else
    {
        l->next = m;
        m->next = e;
        m->c = q;
        m->x = v;
    }
    return;
}

double CBigLinProb::Get(int p, int q)
{
    if (q < p)
    {
        swap(p,q);
    }

    CEntry *e = M[p];
    while ((e->c < q) && (e->next != NULL))
    {
        e = e->next;
    }

    if (e->c == q) return e->x;

    return 0;
}

void CBigLinProb::AddTo(double v, int p, int q)
{
	Put(Get(p,q)+v,p,q);
}

void CBigLinProb::MultA(double *X, double *Y)
{
    int i;
    CEntry *e;

    for(i=0; i<n; i++) Y[i]=0;

    for(i=0; i<n; i++)
    {
        Y[i]+=M[i]->x*X[i];
        e=M[i]->next;
        while(e!=NULL)
        {
            Y[i]+=e->x*X[e->c];
            Y[e->c]+=e->x*X[i];
            e=e->next;
        }
    }
}

double CBigLinProb::Dot(double *X, double *Y)
{
    int i;
    double z;

    for(i=0,z=0; i<n; i++) z+=X[i]*Y[i];

    return z;
}

void CBigLinProb::MultPC(const double *X, double *Y)
{
    // Jacobi preconditioner:
    //	int i;
    // for(i=0;i<n;i++) Y[i]=X[i]/M[i]->x;

    // SSOR preconditioner:
    int i;
    double c;
    CEntry *e;

    c= Lambda*(2.-Lambda);
    for(i=0; i<n; i++) Y[i]=X[i]*c;

    // invert Lower Triangle;
    for(i=0; i<n; i++)
    {
        Y[i]/= M[i]->x;
        e=M[i]->next;
        while(e!=NULL)
        {
            Y[e->c] -= e->x * Y[i] * Lambda;
            e=e->next;
        }
    }

    for(i=0; i<n; i++) Y[i]*=M[i]->x;

    // invert Upper Triangle
    for(i=n-1; i>=0; i--)
    {
        e=M[i]->next;
        while(e!=NULL)
        {
            Y[i] -= e->x * Y[e->c] * Lambda;
            e=e->next;
        }
        Y[i]/= M[i]->x;
    }
}

namespace {

// Snapshot only the strict upper triangle and diagonal, in the exact order
// used by MultA and MultPC. Rebuild for every solve because callers can
// change CEntry values and structure directly between Newton steps.
struct PackedRows
{
    std::vector<double> diagonal, values;
    std::vector<int> columns;
    std::vector<std::size_t> offsets;

    void pack(CEntry *const *rows, int n)
    {
        diagonal.resize(n);
        offsets.resize(static_cast<std::size_t>(n) + 1);
        for (int i = 0; i < n; ++i) {
            diagonal[i] = rows[i]->x;
            for (const CEntry *e = rows[i]->next; e; e = e->next) {
                columns.push_back(e->c);
                values.push_back(e->x);
            }
            offsets[i + 1] = values.size();
        }
    }

    void multiply(const double *x, double *y) const
    {
        const auto n = diagonal.size();
        std::fill(y, y + n, 0.);
        for (std::size_t i = 0; i < n; ++i) {
            y[i] += diagonal[i] * x[i];
            for (auto k = offsets[i]; k < offsets[i + 1]; ++k) {
                y[i] += values[k] * x[columns[k]];
                y[columns[k]] += values[k] * x[i];
            }
        }
    }

    void ssor(const double *x, double *y, double lambda) const
    {
        const auto n = diagonal.size();
        const double scale = lambda * (2. - lambda);
        for (std::size_t i = 0; i < n; ++i)
            y[i] = x[i] * scale;
        for (std::size_t i = 0; i < n; ++i) {
            y[i] /= diagonal[i];
            for (auto k = offsets[i]; k < offsets[i + 1]; ++k)
                y[columns[k]] -= values[k] * y[i] * lambda;
        }
        for (std::size_t i = 0; i < n; ++i)
            y[i] *= diagonal[i];
        for (auto i = n; i-- > 0;) {
            for (auto k = offsets[i]; k < offsets[i + 1]; ++k)
                y[i] -= values[k] * y[columns[k]] * lambda;
            y[i] /= diagonal[i];
        }
    }
};

} // namespace

bool CBigLinProb::PCGSolve(int flag, int maxIterations, int *iterations)
{
    int i;
    double res,res_o,res_new;
    double er,del,rho,pAp;

    m_usedPackedRows = false;
    if (iterations)
        *iterations = 0;

    // quick check for most obvious sign of singularity;
    for(i=0; i<n; i++) if(M[i]->x==0)
        {
            fprintf(stderr,"singular flag tripped at %i of %i\n", i,n);
            return 0;
        }

    // initialize progress bar;
//	TheView->SetDlgItemText(IDC_FRAME1,"Conjugate Gradient Solver");
//	TheView->m_prog1.SetPos(0);
    printf("Conjugate Gradient Solver\n");

    // residual with V=0
    MultPC(b,Z);
    res_o=Dot(Z,b);
    // A homogeneous system has the zero solution regardless of the seed.
    if (res_o == 0 && std::all_of(b, b + n, [](double value) { return value == 0.; }))
    {
        std::fill(V, V + n, 0.);
        return true;
    }
    // Some callers assemble a negative-definite system. The preconditioned
    // residual ratio remains valid when both products have the same sign.
    if (!std::isfinite(res_o) || res_o == 0)
        return false;
    if (flag == 0)
        std::fill(V, V + n, 0.);

    // form residual;
    MultA(V,R);
    for(i=0; i<n; i++) R[i]=b[i]-R[i];

    // form initial search direction;
    MultPC(R,Z);
    for(i=0; i<n; i++) P[i]=Z[i];
    res=Dot(Z,R);
    er = std::sqrt(res / res_o);
    if (!std::isfinite(er))
        return false;
    if (er <= Precision)
        return true;

    // Initial residual checks use the assembled lists. A zero RHS or an
    // already converged warm start needs no second copy of the matrix.
    const char *storage = std::getenv("XFEMM_LEGACY_PCG_STORAGE");
    PackedRows rows;
    if (!storage || std::strcmp(storage, "linked") != 0) {
        rows.pack(M, n);
        m_usedPackedRows = true;
    }

    // Conjugate gradients converge in at most n steps in exact arithmetic,
    // so n is a ceiling that never rejects a solve the theory says should
    // have finished; the floor keeps small problems from being cut short by
    // rounding. Without any ceiling a stalled iteration spins forever.
    const int iterationLimit = (maxIterations > 0) ? maxIterations : std::max(1000, n);

    // do iteration;
    int iter = 0;
    do
    {
        // step i)
        if (m_usedPackedRows)
            rows.multiply(P, U);
        else
            MultA(P, U);
        pAp=Dot(P,U);
        if (!std::isfinite(pAp) || pAp == 0)
            return false;
        del=res/pAp;

        for(i=0; i<n; i++)
        {
            // step ii)
            V[i]+=(del*P[i]);

            // step iii)
            R[i]-=(del*U[i]);
        }

        if (iterations)
            ++*iterations;

        // step iv)
        if (m_usedPackedRows)
            rows.ssor(R, Z, Lambda);
        else
            MultPC(R, Z);
        res_new=Dot(Z,R);
        rho=res_new/res;
        res=res_new;

        // step v)
        for(i=0; i<n; i++) P[i]=Z[i]+(rho*P[i]);

        // have we converged yet?
        er=sqrt(res/res_o);

        // A breakdown -- a singular or indefinite operator, or a zero pAp --
        // surfaces as a non-finite residual ratio. The loop condition alone
        // would treat that as convergence, because NaN > Precision is false,
        // and the caller would receive an infinite solution reported as good.
        if (!std::isfinite(er))
        {
            fprintf(stderr, "conjugate gradient breakdown after %i iterations\n",
                    iter + 1);
            return false;
        }
//        prg2=(int) (20.*log10(er)/(log10(Precision)));
//        if(prg2>prg1)
//        {
//            prg1=prg2;
//            prg2=(prg1*5);
//            if(prg2>100) prg2=100;
//			TheView->m_prog1.SetPos(prg2);
//			TheView->InvalidateRect(NULL, FALSE);
//			TheView->UpdateWindow();
//        }

    }
    while(er>Precision && ++iter<iterationLimit);

    if (er>Precision)
    {
        fprintf(stderr,
                "conjugate gradient failed to converge in %i iterations "
                "(residual ratio %g, requested %g)\n",
                iterationLimit, er, Precision);
        return false;
    }

    return true;
}

void CBigLinProb::SetValue(int i, double x)
{
    int k,fst,lst;
    double z;

    if(bdw==0)
    {
        fst=0;
        lst=n;
    }
    else
    {
        fst=i-bdw;
        if (fst<0) fst=0;
        lst=i+bdw;
        if (lst>n) lst=n;
    }

    for(k=fst; k<lst; k++)
    {
        z=Get(k,i);
        if(z!=0)
        {
            b[k]=b[k]-(z*x);
            if(i!=k) Put(0.,k,i);
        }
    }
    b[i]=Get(i,i)*x;
}

void CBigLinProb::SetValues(const std::vector<std::pair<int, double>> &values)
{
    // For few or narrow constraints a full traversal costs more than
    // scanning the bands. A zero bandwidth means a full column search.
    if (values.size() <= 1 || (bdw > 0 && values.size() <= static_cast<std::size_t>(n / bdw))) {
        for (const auto &v : values)
            SetValue(v.first, v.second);
        return;
    }

    // M stores only the upper triangle. Index earlier rows for just the
    // constrained columns, once per batch. No pointers survive reassembly.
    std::vector<int> slot(n, -1);
    int count = 0;
    for (const auto &v : values)
        if (slot[v.first] == -1)
            slot[v.first] = count++;
    std::vector<std::vector<std::pair<int, CEntry *>>> incoming(count);
    for (int row = 0; row < n; ++row)
        for (CEntry *e = M[row]->next; e; e = e->next) {
            const int index = slot[e->c];
            if (index >= 0 && (!bdw || e->c - row <= bdw))
                incoming[index].emplace_back(row, e);
        }

    // Replay in the original order, including duplicate endpoints. An
    // eliminated edge shifts the opposite RHS only on its first visit.
    // Preserve SetValue's half-open [i-bdw, i+bdw) search interval.
    for (const auto &v : values) {
        const int i = v.first;
        const auto eliminate = [&](int row, CEntry *e) {
            if (e->x != 0.) {
                b[row] -= e->x * v.second;
                e->x = 0.;
            }
        };
        for (const auto &entry : incoming[slot[i]])
            eliminate(entry.first, entry.second);
        for (CEntry *e = M[i]->next; e && (!bdw || e->c - i < bdw); e = e->next)
            eliminate(e->c, e);
        b[i] = M[i]->x * v.second;
    }
}

void CBigLinProb::Wipe()
{
    int i;
    CEntry *e;

    for(i=0; i<n; i++)
    {
        b[i]=0.;
        e=M[i];
        do
        {
            e->x=0;
            e=e->next;
        }
        while(e!=NULL);
    }
}

void CBigLinProb::AntiPeriodicity(int i, int j)
{
    int k,fst,lst;
    double v1,v2,c;

#ifdef KLUDGE
    int tmpbdw=bdw;
    bdw=0;
#endif

    if (j<i)
        swap(j,i);

    if(bdw==0)
    {
        fst=0;
        lst=n;
    }
    else
    {
        fst=i-bdw;
        if (fst<0) fst=0;
        lst=j+bdw;
        if (lst>n) lst=n;
    }

    for(k=fst; k<lst; k++)
    {
        if((k!=i) && (k!=j))
        {
            v1=Get(k,i);
            v2=Get(k,j);
            if ((v1!=0) || (v2!=0))
            {
                c=(v1-v2)/2.;
                Put(c,k,i);
                Put(-c,k,j);
            }
        }
        if((k==i+bdw) && (k<j-bdw) && (bdw!=0)) k=j-bdw;
    }

    c=0.5*(Get(i,i)+Get(j,j));
    Put(c,i,i);
    Put(c,j,j);

    c=0.5*(b[i]-b[j]);
    b[i]=c;
    b[j]=-c;

#ifdef KLUDGE
    bdw=tmpbdw;
#endif
}

void CBigLinProb::Periodicity(int i, int j)
{
    int k,fst,lst;
    double v1,v2,c;

#ifdef KLUDGE
    int tmpbdw=bdw;
    bdw=0;
#endif

    if (j<i)
        swap(j,i);

    if(bdw==0)
    {
        fst=0;
        lst=n;
    }
    else
    {
        fst=i-bdw;
        if (fst<0) fst=0;
        lst=j+bdw;
        if (lst>n) lst=n;
    }

    for(k=fst; k<lst; k++)
    {
        if((k!=i) && (k!=j))
        {
            v1=Get(k,i);
            v2=Get(k,j);
            if ((v1!=0) || (v2!=0))
            {
                c=(v1+v2)/2.;
                Put(c,k,i);
                Put(c,k,j);
            }
        }
        if((k==i+bdw) && (k<j-bdw) && (bdw!=0)) k=j-bdw;
    }

    c=(Get(i,i)+Get(j,j))/2.;
    Put(c,i,i);
    Put(c,j,j);

    c=0.5*(b[i]+b[j]);
    b[i]=c;
    b[j]=c;

#ifdef KLUDGE
    bdw=tmpbdw;
#endif
}


// a diagnostic routine to check whether that the bandwidth of the
// constructed matrix is actually consistent with a priori bandwidth.
void CBigLinProb::ComputeBandwidth()
{
    CEntry *e;
    int k,bw,maxbw;

    for(maxbw=0,k=0; k<n; k++)
    {
        e=M[k];
        while(e->next != NULL) e=e->next;
        bw=e->c - k;
        if (bw>maxbw) maxbw=bw;
    }

//	MsgBox("Assumed Bandwidth = %i\nActual Bandwidth = %i",bdw,maxbw);

    printf("Assumed Bandwidth = %i\nActual Bandwidth = %i", bdw, maxbw);
}
