/****************  Multigrid written on May 10, 2019 in UC Berkeley   **************/

#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<time.h>
//#include "mpi.h"
/*
#include</export/home/duanchao/fftw3/include/fftw3.h>
#include </exportData2/opt/include/gsl/gsl_blas.h>
#include </exportData2/opt/include/gsl/gsl_linalg.h>
*/

#define MaxIT 1e4           //Maximum iteration steps



#define Pi 3.141592653589
#define Pi_2  Pi*2.0
#define Pi_4  Pi*4.0
#define Pi_02  Pi*0.5

//*************** UA=V *****************
#define U(n,m) up[m + NxNyNz*n]  // solving matrx //
#define V(n) vp[n]   // total eletric number density //
#define A(n) ap[n]   // potential (psai) //

int Nx,Ny,NxNyNz;
int Nx1;
double lx,ly,dx,dy,dx_sq,dxdy;
double eps_0,eps_r1,eps_r2,eps1,eps2;  // relative permittivity of water //
double ***qs;
//double **Matr;

int Z_plus,Z_minus;  // valency of free ions //
double c_plus,c_minus;  // number density of free ions //
double rho_fix;  // number density of fixed ions //
double sigm_surf;  // surface density //
double R0,A0;

int iter;
double err_sum,Sm1;
double err_check;
//double rx,ry;
double r_Bjer,r_Deby1,r_Deby2;
double lamb,lamb0;
double dx2_eps1,dx2_eps2;

double diff;

double a11,a12,a21,a22;
double b1,b2;
double det,det1,det2;
double A1,A2;

// Born energy //
double a_plus,a_minus;
double u1_plus,u1_minus;
double u2_plus,u2_minus;

double pot1,pot2,c2_plus,c2_minus;

double fugac_plus,fugac_minus;



int max_iter;
double tol;
int iter_LU;

double lamb_ADI;
int ADI_Max;

clock_t start, finish;    
double  duration;

double time_tot;


double *rx,*ry;
double *dx_rx_plus,*dx_rx_minus;

int Ns;
double ls,ds;

int count;

double *psi,*rho;
////////////////////////////////



/////// Gauss-Seidel ///////
int MaxIT_Relax;
double err_Max;
double wopt_Relax;

double omega_GS;

double **Aij_Smooth;
double *func_in,*func_out;


/////// multigrid ///////
int MG_order;
int MaxCycl_MG;

void MG_Parameter(int nx,int ny);
void MG_get_Aij_Smooth(int nx,int ny,double **aij_Smooth,double *f_in);
void MG_get_Residue(int nx,int ny,double **aij_Smooth,double *f_in,double *f_out,double *res);
void MG_Smooth_GS(int nx,int ny,double **aij_Smooth,double *f_in,double *f_out,int iter_max);   // Gauss-Seidel //
void MG_Smooth_GS_RB(int nx,int ny,double **aij_Smooth,double *f_in,double *f_out,int iter_max);   // Gauss-Seidel red-black //
void MG_Restrict_h_to_2h(int nx,int ny,double *f_in,double *f_out);
void MG_Prolongate_2h_to_h(int nx,int ny,double *f_in,double *f_out);

void MG_V_shape(int mg_order);

/////////////////////////


char FEname[30];

int main(int argc, char **argv)
{

	int i,j,ijk;

	FILE *fp;
	//char comment[201];

	int iseed=-3;
	time_t ts;
	iseed=time(&ts);
	//srand48(iseed);


//***************** solve AB=C ******************
	fp=fopen("Data/ab.txt","r");
	fscanf(fp,"%lf,%lf",&lx,&ly);
	fscanf(fp,"%d,%d",&Nx,&Ny);
    fscanf(fp,"%lf,%lf,%d",&wopt_Relax,&err_Max,&MaxIT_Relax);
    fscanf(fp,"%lf",&omega_GS);
    fscanf(fp,"%d,%d",&MG_order,&MaxCycl_MG);
	fclose(fp);


	dx=lx/(Nx-1);
	dy=ly/(Ny-1);

	NxNyNz=Nx*Ny;
	dxdy=pow((dx/dy),2);


	printf("Nx=%d,Ny=%d\n",Nx,Ny);

	fp=fopen("Data/fet.dat","w");
	fprintf(fp,"lx=%10.3e,ly=%10.3e\n",lx,ly);
	fprintf(fp,"Nx=%d,Ny=%d\n",Nx,Ny);
	fprintf(fp,"dx=%10.4e,dy=%10.4e,dxdy=%10.4e\n",dx,dy,dxdy);

    fprintf(fp,"wopt_Relax=%10.3e,err_Max=%10.3e,MaxIT_Relax=%d\n",wopt_Relax,err_Max,MaxIT_Relax);
    fprintf(fp,"omega_GS=%10.4e\n",omega_GS);
    fprintf(fp,"MG_order=%d,MaxCycl_MG=%d\n",MG_order,MaxCycl_MG);
	
	fclose(fp);


	rx=(double *)malloc(sizeof(double)*Nx);
	ry=(double *)malloc(sizeof(double)*Ny);



	for(i=0;i<Nx;i++)
	{
		rx[i]=(i+0.0)*dx;  ////////////
	}
	for(j=0;j<Ny;j++)
	{
		ry[j]=(j+0.0)*dy;
	}


	dx_rx_plus=(double *)malloc(sizeof(double)*Nx);
	dx_rx_minus=(double *)malloc(sizeof(double)*Nx);

	for(i=0;i<Nx;i++)
	{
		dx_rx_plus[i]=1.0+0.5*dx/rx[i];
		dx_rx_minus[i]=1.0-0.5*dx/rx[i];
	}

    /*
	qs=(double ***)malloc(sizeof(double)*Nx);
	for(i=0;i<Nx;i++)
	{
		qs[i]=(double **)malloc(sizeof(double)*Ny);

		for(j=0;j<Ny;j++)
		{
			qs[i][j]=(double *)malloc(sizeof(double)*Ns);
		}
	}

	for(i=0;i<Nx;i++)for(j=0;j<Ny;j++)for(is=0;is<Ns;is++)
	{
		qs[i][j][is]=0.0;
	}
    */


    psi=(double *)malloc(sizeof(double)*NxNyNz);
    rho=(double *)malloc(sizeof(double)*NxNyNz);

    ////////////////////// Gauss-Seidel //////////////////////

    fp=fopen("Data/function_in.dat","w");

    for(j=0;j<Ny;j++)for(i=0;i<Nx;i++)
    {
        ijk=j*Nx+i;

        psi[ijk]=cos(Pi_02*rx[i])*cos(Pi_02*ry[j]);

        fprintf(fp,"%10.3e %10.3e %10.5e\n",rx[i],ry[j],psi[ijk]);
    }
    fclose(fp);




    time_tot=0.0;
    start = clock();

    ///////////////////////// initial the unknowns ///////////////////////////////
    for(j=0;j<Ny;j++)for(i=0;i<Nx;i++)
    {
        ijk=j*Nx+i;
        psi[ijk]=0.0;  // initial guess //
        //func_out[ijk]=cos(Pi_02*rx[i])*cos(Pi_02*ry[j]);

        if(i!=0)
        {
            rho[ijk]=-0.5*Pi*Pi*cos(Pi_02*ry[j])*(cos(Pi_02*rx[i])+sin(Pi_02*rx[i])/Pi/rx[i]);
        }
        else
        {
            rho[ijk]=-0.5*Pi*Pi*cos(Pi_02*ry[j])*(cos(Pi_02*rx[i])+0.5);
        }
    }
    ///////////////////////////////////////////////////////////////////////////////



    //MG_get_Aij_Smooth(Nx,Ny,Aij_Smooth,func_in);
    //MG_Smooth_GS_RB(Nx,Ny,Aij_Smooth,func_in,func_out,MaxIT_Relax);

    MG_V_shape(MG_order);


    finish = clock();    
    duration = (double)(finish - start) / CLOCKS_PER_SEC;
    time_tot = duration;
    printf( "%.12e seconds\n", time_tot);


    /////////////////////////////////////////////////////////////////////////////////////
    fp=fopen("Data/function_out.dat","w");

    for(j=0;j<Ny;j++)for(i=0;i<Nx;i++)
    {
        ijk=j*Nx+i;

        fprintf(fp,"%10.3e %10.3e %10.5e\n",rx[i],ry[j],psi[ijk]);
    }
    fclose(fp);
    /////////////////////////////////////////////////////////////////////////////////////


    


/////////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////////
exit(0);


	free(rx);
	free(ry);

	free(dx_rx_plus);
	free(dx_rx_minus);

    free(psi);
    free(rho);

}





void MG_Parameter(int nx,int ny)
{
    int i, j;

    dx=lx/(nx-1);
    dy=ly/(ny-1);

    dx_sq=dx*dx;

    dxdy=pow((dx/dy),2);

    for(i=0;i<nx;i++)
    {
        rx[i]=(i+0.0)*dx;  ////////////
    }
    for(j=0;j<ny;j++)
    {
        ry[j]=(j+0.0)*dy;
    }

    for(i=0;i<nx;i++)
    {
        dx_rx_plus[i]=1.0+0.5*dx/rx[i];
        dx_rx_minus[i]=1.0-0.5*dx/rx[i];
    }

    //printf("Parameter over\n");

}



void MG_get_Aij_Smooth(int nx,int ny,double **aij_Smooth,double *f_in)
{
    int i, j, ijk;

    int nxy;

    nxy=nx*ny;


    //////////////////// generate Aij_Smooth ////////////////
    for(j=0;j<ny;j++)for(i=0;i<nx;i++)
    {

        ijk=j*nx+i;

        if(i==0)   // dpsi[0,y]/dx=0
        {
            f_in[ijk]*=dx_sq;

            if(j==0)
            {
                aij_Smooth[ijk][2]=-4.0-2.0*dxdy;

                aij_Smooth[ijk][3]=4.0;

                aij_Smooth[ijk][4]=2.0*dxdy;
            }
            else if(j==ny-1)
            {
                aij_Smooth[ijk][0]=dxdy;  //aij_Smooth[ijk][0]=0.0;

                aij_Smooth[ijk][2]=-4.0-2.0*dxdy;

                aij_Smooth[ijk][3]=4.0;
            }
            else
            {
                aij_Smooth[ijk][0]=dxdy;

                aij_Smooth[ijk][2]=-4.0-2.0*dxdy;

                aij_Smooth[ijk][3]=4.0;

                aij_Smooth[ijk][4]=dxdy;
            }
        }
        else if(i==nx-1)  // psi[Lx,y]=0
        {
            f_in[ijk]=0.0;
            
            aij_Smooth[ijk][2]=1.0;
        }
        else if(j==0)  // dpsi[x,0]/dy=0
        {
            if((i!=0)||(i!=nx-1))
            {
                f_in[ijk]*=dx_sq;

                aij_Smooth[ijk][1]=dx_rx_minus[i];

                aij_Smooth[ijk][2]=-2.0*(1.0+dxdy);

                aij_Smooth[ijk][3]=dx_rx_plus[i];

                aij_Smooth[ijk][4]=2.0*dxdy;
            }
        }
        else if(j==ny-1)  // psi[x,Ly]=0
        {
            if((i!=0)||(i!=nx-1))
            {
                f_in[ijk]=0.0;

                aij_Smooth[ijk][2]=1.0;
            }
        }
        else
        {
            f_in[ijk]*=dx_sq;
            
            aij_Smooth[ijk][0]=dxdy;

            aij_Smooth[ijk][1]=dx_rx_minus[i];

            aij_Smooth[ijk][2]=-2.0*(1.0+dxdy);

            aij_Smooth[ijk][3]=dx_rx_plus[i];

            aij_Smooth[ijk][4]=dxdy;
        }
        //////////////////////////////////
    }

}





void MG_Smooth_GS(int nx,int ny,double **aij_Smooth,double *f_in,double *f_out,int iter_max)
{
    int i, j, ijk;
    double *f_out_old;
    double Rijk;

    int iter_GS;
    double err,diff;

    int nxy;


    nxy=nx*ny;


    f_out_old=(double *)malloc(sizeof(double)*nxy);


    ///////////////////// Gauss-Seidel red-black iteration /////////////////////
    iter_GS=0;

    do
    {
        iter_GS=iter_GS+1;

        for(ijk=0;ijk<nxy;ijk++)
        {
            f_out_old[ijk]=f_out[ijk];
        }

        for(j=0;j<ny;j++)for(i=0;i<nx;i++)
        {


                ijk=j*nx+i;

                Rijk=f_in[ijk];

                if(i==0)   // dpsi[0,y]/dx=0
                {

                    if(j==0)
                    {
                        Rijk+=-aij_Smooth[ijk][2]*f_out_old[ijk]  // (i, j) //
                            -aij_Smooth[ijk][3]*f_out_old[ijk+1]  // (i+1, j) //
                            -aij_Smooth[ijk][4]*f_out_old[ijk+nx];  // (i, j+1) //
                    }
                    else if(j==ny-1)
                    {
                        Rijk+=-aij_Smooth[ijk][0]*f_out[ijk-nx]  // (i, j-1) //
                            -aij_Smooth[ijk][2]*f_out_old[ijk]  // (i, j) //
                            -aij_Smooth[ijk][3]*f_out_old[ijk+1];  // (i+1, j) //
                    }
                    else
                    {
                        Rijk+=-aij_Smooth[ijk][0]*f_out[ijk-nx]  // (i, j-1) //
                            -aij_Smooth[ijk][2]*f_out_old[ijk]  // (i, j) //
                            -aij_Smooth[ijk][3]*f_out_old[ijk+1]  // (i+1, j) //
                            -aij_Smooth[ijk][4]*f_out_old[ijk+nx];  // (i, j+1) //
                    }

                }
                else if(i==nx-1)  // psi[Lx,y]=0
                {
                    Rijk+=-aij_Smooth[ijk][2]*f_out_old[ijk];  // (i, j) //
                }
                else if(j==0)  // dpsi[x,0]/dy=0
                {
                    if((i!=0)||(i!=nx-1))
                    {
                        Rijk+=-aij_Smooth[ijk][1]*f_out[ijk-1]  // (i-1, j) //
                            -aij_Smooth[ijk][2]*f_out_old[ijk]  // (i, j) //
                            -aij_Smooth[ijk][3]*f_out_old[ijk+1]  // (i+1, j) //
                            -aij_Smooth[ijk][4]*f_out_old[ijk+nx];  // (i, j+1) //
                    }
                }
                else if(j==ny-1)  // psi[x,Ly]=0
                {
                    if((i!=0)||(i!=nx-1))
                    {
                        Rijk+=-aij_Smooth[ijk][2]*f_out_old[ijk];  // (i, j) //
                    }
                }
                else
                {

                    Rijk+=-aij_Smooth[ijk][0]*f_out[ijk-nx]  // (i, j-1) //
                        -aij_Smooth[ijk][1]*f_out[ijk-1]  // (i-1, j) //
                        -aij_Smooth[ijk][2]*f_out_old[ijk]  // (i, j) //
                        -aij_Smooth[ijk][3]*f_out_old[ijk+1]  // (i+1, j) //
                        -aij_Smooth[ijk][4]*f_out_old[ijk+nx];  // (i, j+1) //
                }
            
                f_out[ijk]=f_out_old[ijk]+omega_GS*Rijk/aij_Smooth[ijk][2];

        }


        err=0.0;
        for(ijk=0;ijk<nxy;ijk++)
        {
            diff=pow((f_out[ijk]-f_out_old[ijk]),2);
            if(diff>err)err=diff;
        }
        err=sqrt(err);

        /*
        for(ijk=0;ijk<nxy;ijk++)
        {
            func_out[ijk]=wopt_Relax*func_out[ijk]+(1.0-wopt_Relax)*f_out_old[ijk];
        }
        */


        //if(iter_GS%20==0)printf("err=%10.5e,iter_GS=%d\n",err,iter_GS);


    }while(err>err_Max&&iter_GS<iter_max);


    free(f_out_old);

    //printf("err_GS_RB=%10.3e\n",err);
    //printf("MG_Smooth_GS_RB over\n");

}



void MG_Smooth_GS_RB(int nx,int ny,double **aij_Smooth,double *f_in,double *f_out,int iter_max)
{
    int i, j, ijk;
    int sum_ij;
    double *f_out_old;
    double Rijk;

    int iter_GS;
    double err,diff;

    int nxy;


    nxy=nx*ny;


    f_out_old=(double *)malloc(sizeof(double)*nxy);


    ///////////////////// Gauss-Seidel red-black iteration /////////////////////
    iter_GS=0;

    do
    {
        iter_GS=iter_GS+1;

        for(ijk=0;ijk<nxy;ijk++)
        {
            f_out_old[ijk]=f_out[ijk];
        }

        for(j=0;j<ny;j++)for(i=0;i<nx;i++)
        {
            sum_ij=i+j;

            if(sum_ij%2==0)   // along even line //
            {

                ijk=j*nx+i;

                Rijk=f_in[ijk];

                if(i==0)   // dpsi[0,y]/dx=0
                {

                    if(j==0)
                    {
                        Rijk+=-aij_Smooth[ijk][2]*f_out[ijk]  // (i, j) //
                            -aij_Smooth[ijk][3]*f_out[ijk+1]  // (i+1, j) //
                            -aij_Smooth[ijk][4]*f_out[ijk+nx];  // (i, j+1) //
                    }
                    else if(j==ny-1)
                    {
                        Rijk+=-aij_Smooth[ijk][0]*f_out[ijk-nx]  // (i, j-1) //
                            -aij_Smooth[ijk][2]*f_out[ijk]  // (i, j) //
                            -aij_Smooth[ijk][3]*f_out[ijk+1];  // (i+1, j) //
                    }
                    else
                    {
                        Rijk+=-aij_Smooth[ijk][0]*f_out[ijk-nx]  // (i, j-1) //
                            -aij_Smooth[ijk][2]*f_out[ijk]  // (i, j) //
                            -aij_Smooth[ijk][3]*f_out[ijk+1]  // (i+1, j) //
                            -aij_Smooth[ijk][4]*f_out[ijk+nx];  // (i, j+1) //
                    }

                }
                else if(i==nx-1)  // psi[Lx,y]=0
                {
                    Rijk+=-aij_Smooth[ijk][2]*f_out[ijk];  // (i, j) //
                }
                else if(j==0)  // dpsi[x,0]/dy=0
                {
                    if((i!=0)||(i!=nx-1))
                    {
                        Rijk+=-aij_Smooth[ijk][1]*f_out[ijk-1]  // (i-1, j) //
                            -aij_Smooth[ijk][2]*f_out[ijk]  // (i, j) //
                            -aij_Smooth[ijk][3]*f_out[ijk+1]  // (i+1, j) //
                            -aij_Smooth[ijk][4]*f_out[ijk+nx];  // (i, j+1) //
                    }
                }
                else if(j==ny-1)  // psi[x,Ly]=0
                {
                    if((i!=0)||(i!=nx-1))
                    {
                        Rijk+=-aij_Smooth[ijk][2]*f_out[ijk];  // (i, j) //
                    }
                }
                else
                {

                    Rijk+=-aij_Smooth[ijk][0]*f_out[ijk-nx]  // (i, j-1) //
                        -aij_Smooth[ijk][1]*f_out[ijk-1]  // (i-1, j) //
                        -aij_Smooth[ijk][2]*f_out[ijk]  // (i, j) //
                        -aij_Smooth[ijk][3]*f_out[ijk+1]  // (i+1, j) //
                        -aij_Smooth[ijk][4]*f_out[ijk+nx];  // (i, j+1) //
                }
            
                f_out[ijk]=f_out_old[ijk]+omega_GS*Rijk/aij_Smooth[ijk][2];
            }

        }


        for(j=0;j<ny;j++)for(i=0;i<nx;i++)
        {
            sum_ij=i+j;

            if(sum_ij%2!=0)   // along odd line //
            {

                ijk=j*nx+i;

                Rijk=f_in[ijk];

                if(i==0)   // dpsi[0,y]/dx=0
                {

                    if(j==0)
                    {
                        Rijk+=-aij_Smooth[ijk][2]*f_out[ijk]  // (i, j) //
                            -aij_Smooth[ijk][3]*f_out[ijk+1]  // (i+1, j) //
                            -aij_Smooth[ijk][4]*f_out[ijk+nx];  // (i, j+1) //
                    }
                    else if(j==ny-1)
                    {
                        Rijk+=-aij_Smooth[ijk][0]*f_out[ijk-nx]  // (i, j-1) //
                            -aij_Smooth[ijk][2]*f_out[ijk]  // (i, j) //
                            -aij_Smooth[ijk][3]*f_out[ijk+1];  // (i+1, j) //
                    }
                    else
                    {
                        Rijk+=-aij_Smooth[ijk][0]*f_out[ijk-nx]  // (i, j-1) //
                            -aij_Smooth[ijk][2]*f_out[ijk]  // (i, j) //
                            -aij_Smooth[ijk][3]*f_out[ijk+1]  // (i+1, j) //
                            -aij_Smooth[ijk][4]*f_out[ijk+nx];  // (i, j+1) //
                    }

                }
                else if(i==nx-1)  // psi[Lx,y]=0
                {
                    Rijk+=-aij_Smooth[ijk][2]*f_out[ijk];  // (i, j) //
                }
                else if(j==0)  // dpsi[x,0]/dy=0
                {
                    if((i!=0)||(i!=nx-1))
                    {
                        Rijk+=-aij_Smooth[ijk][1]*f_out[ijk-1]  // (i-1, j) //
                            -aij_Smooth[ijk][2]*f_out[ijk]  // (i, j) //
                            -aij_Smooth[ijk][3]*f_out[ijk+1]  // (i+1, j) //
                            -aij_Smooth[ijk][4]*f_out[ijk+nx];  // (i, j+1) //
                    }
                }
                else if(j==ny-1)  // psi[x,Ly]=0
                {
                    if((i!=0)||(i!=nx-1))
                    {
                        Rijk+=-aij_Smooth[ijk][2]*f_out[ijk];  // (i, j) //
                    }
                }
                else
                {

                    Rijk+=-aij_Smooth[ijk][0]*f_out[ijk-nx]  // (i, j-1) //
                        -aij_Smooth[ijk][1]*f_out[ijk-1]  // (i-1, j) //
                        -aij_Smooth[ijk][2]*f_out[ijk]  // (i, j) //
                        -aij_Smooth[ijk][3]*f_out[ijk+1]  // (i+1, j) //
                        -aij_Smooth[ijk][4]*f_out[ijk+nx];  // (i, j+1) //
                }
            
                f_out[ijk]=f_out_old[ijk]+omega_GS*Rijk/aij_Smooth[ijk][2];

            }

        }


        err=0.0;
        for(ijk=0;ijk<nxy;ijk++)
        {
            diff=pow((f_out[ijk]-f_out_old[ijk]),2);
            if(diff>err)err=diff;
        }
        err=sqrt(err);

        /*
        for(ijk=0;ijk<nxy;ijk++)
        {
            func_out[ijk]=wopt_Relax*func_out[ijk]+(1.0-wopt_Relax)*f_out_old[ijk];
        }
        */


        //if(iter_GS%20==0)printf("err=%10.5e,iter_GS=%d\n",err,iter_GS);


    }while(err>err_Max&&iter_GS<iter_max);


    free(f_out_old);

    //printf("err_GS_RB=%10.3e\n",err);
    //printf("MG_Smooth_GS_RB over\n");

}



void MG_get_Residue(int nx,int ny,double **aij_Smooth,double *f_in,double *f_out,double *res)
{
    int i, j, ijk;

    int nxy;


    nxy=nx*ny;


    for(j=0;j<ny;j++)for(i=0;i<nx;i++)
    {
        ijk=j*nx+i;
        //f_out[ijk]=cos(Pi_02*rx[i])*cos(Pi_02*ry[j]);
    }
    


    for(j=0;j<ny;j++)for(i=0;i<nx;i++)
    {
        ijk=j*nx+i;

        res[ijk]=0.0;

        if(i==0)   // dpsi[0,y]/dx=0
        {
            if(j==0)
            {
                res[ijk]=f_in[ijk]
                    -aij_Smooth[ijk][2]*f_out[ijk]  // (i, j) //
                    -aij_Smooth[ijk][3]*f_out[ijk+1]  // (i+1, j) //
                    -aij_Smooth[ijk][4]*f_out[ijk+nx];  // (i, j+1) //
            }
            else if(j==ny-1)
            {
                res[ijk]=f_in[ijk]
                    -aij_Smooth[ijk][0]*f_out[ijk-nx]  // (i, j-1) //
                    -aij_Smooth[ijk][2]*f_out[ijk]  // (i, j) //
                    -aij_Smooth[ijk][3]*f_out[ijk+1];  // (i+1, j) //
            }
            else
            {
                res[ijk]=f_in[ijk]
                    -aij_Smooth[ijk][0]*f_out[ijk-nx]  // (i, j-1) //
                    -aij_Smooth[ijk][2]*f_out[ijk]  // (i, j) //
                    -aij_Smooth[ijk][3]*f_out[ijk+1]  // (i+1, j) //
                    -aij_Smooth[ijk][4]*f_out[ijk+nx];  // (i, j+1) //
            }
        }
        else if(i==nx-1)  // psi[Lx,y]=0
        {
            res[ijk]=f_in[ijk]
                -aij_Smooth[ijk][2]*f_out[ijk];  // (i, j) //
        }
        else if(j==0)  // dpsi[x,0]/dy=0
        {
            if((i!=0)||(i!=nx-1))
            {
                res[ijk]=f_in[ijk]
                    -aij_Smooth[ijk][1]*f_out[ijk-1]  // (i-1, j) //
                    -aij_Smooth[ijk][2]*f_out[ijk]  // (i, j) //
                    -aij_Smooth[ijk][3]*f_out[ijk+1]  // (i+1, j) //
                    -aij_Smooth[ijk][4]*f_out[ijk+nx];  // (i, j+1) //
            }
        }
        else if(j==ny-1)  // psi[x,Ly]=0
        {
            if((i!=0)||(i!=nx-1))
            {
                res[ijk]=f_in[ijk]
                    -aij_Smooth[ijk][2]*f_out[ijk];  // (i, j) //
            }
        }
        else
        {
            res[ijk]=f_in[ijk]
                -aij_Smooth[ijk][0]*f_out[ijk-nx]  // (i, j-1) //
                -aij_Smooth[ijk][1]*f_out[ijk-1]  // (i-1, j) //
                -aij_Smooth[ijk][2]*f_out[ijk]  // (i, j) //
                -aij_Smooth[ijk][3]*f_out[ijk+1]  // (i+1, j) //
                -aij_Smooth[ijk][4]*f_out[ijk+nx];  // (i, j+1) //
        }

    }

}



void MG_Restrict_h_to_2h(int nx,int ny,double *f_in,double *f_out)  // full weighting //  P42
{
    int i,j,ijk;
    int i1,j1,ijk1;
    int nx1,ny1,nxy1;

    int nxy;

    nxy=nx*ny;

    nx1=(nx-1)*2+1;
    ny1=(ny-1)*2+1;
    nxy1=nx1*ny1;

    //printf("nx1=%d,ny1=%d\n",nx1,ny1); exit(0);


    for(j=0;j<ny;j++)for(i=0;i<nx;i++)
    {
        ijk=j*nx+i;

        func_out[ijk]=0.0;  // clear //

        i1=i*2;
        j1=j*2;


        if(i==0)
        {
            if(j==0)
            {
                ijk1=j1*nx1+i1;
                func_out[ijk]+=4.0*func_in[ijk1];

                ijk1=j1*nx1+(i1+1);
                func_out[ijk]+=2.0*func_in[ijk1]*2.0;

                ijk1=(j1+1)*nx1+i1;
                func_out[ijk]+=2.0*func_in[ijk1]*2.0;

                ijk1=(j1+1)*nx1+(i1+1);
                func_out[ijk]+=func_in[ijk1]*4.0;
            }
            else if(j==ny-1)
            {
                ijk1=j1*nx1+i1;
                func_out[ijk]+=4.0*func_in[ijk1];

                ijk1=j1*nx1+(i1+1);
                func_out[ijk]+=2.0*func_in[ijk1]*2.0;

                ijk1=(j1-1)*nx1+i1;
                func_out[ijk]+=2.0*func_in[ijk1]*2.0;

                ijk1=(j1-1)*nx1+(i1+1);
                func_out[ijk]+=func_in[ijk1]*4.0;
            }
            else
            {
                ijk1=j1*nx1+i1;
                func_out[ijk]+=4.0*func_in[ijk1];

                ijk1=j1*nx1+(i1+1);
                func_out[ijk]+=2.0*func_in[ijk1]*2.0;

                ijk1=(j1-1)*nx1+i1;
                func_out[ijk]+=2.0*func_in[ijk1];

                ijk1=(j1+1)*nx1+i1;
                func_out[ijk]+=2.0*func_in[ijk1];

                ijk1=(j1-1)*nx1+(i1+1);
                func_out[ijk]+=func_in[ijk1]*2.0;

                ijk1=(j1+1)*nx1+(i1+1);
                func_out[ijk]+=func_in[ijk1]*2.0;
            }
        }
        else if(i==nx-1)
        {
            if(j==0)
            {
                ijk1=j1*nx1+i1;
                func_out[ijk]+=4.0*func_in[ijk1];

                ijk1=j1*nx1+(i1-1);
                func_out[ijk]+=2.0*func_in[ijk1];

                ijk1=(j1+1)*nx1+i1;
                func_out[ijk]+=2.0*func_in[ijk1];

                ijk1=(j1+1)*nx1+(i1-1);
                func_out[ijk]+=func_in[ijk1];
            }
            else if(j==ny-1)
            {
                ijk1=j1*nx1+i1;
                func_out[ijk]+=4.0*func_in[ijk1];

                ijk1=j1*nx1+(i1-1);
                func_out[ijk]+=2.0*func_in[ijk1];

                ijk1=(j1-1)*nx1+i1;
                func_out[ijk]+=2.0*func_in[ijk1];

                ijk1=(j1-1)*nx1+(i1-1);
                func_out[ijk]+=func_in[ijk1];
            }
            else
            {
                ijk1=j1*nx1+i1;
                func_out[ijk]+=4.0*func_in[ijk1];

                ijk1=j1*nx1+(i1-1);
                func_out[ijk]+=2.0*func_in[ijk1];

                ijk1=(j1-1)*nx1+i1;
                func_out[ijk]+=2.0*func_in[ijk1];

                ijk1=(j1+1)*nx1+i1;
                func_out[ijk]+=2.0*func_in[ijk1];

                ijk1=(j1-1)*nx1+(i1-1);
                func_out[ijk]+=func_in[ijk1];

                ijk1=(j1+1)*nx1+(i1-1);
                func_out[ijk]+=func_in[ijk1];
            }
        }
        else if(j==0)
        {
            if(i!=0&&i!=nx-1)
            {
                ijk1=j1*nx1+i1;
                func_out[ijk]+=4.0*func_in[ijk1];

                ijk1=j1*nx1+(i1+1);
                func_out[ijk]+=2.0*func_in[ijk1];

                ijk1=j1*nx1+(i1-1);
                func_out[ijk]+=2.0*func_in[ijk1];

                ijk1=(j1+1)*nx1+i1;
                func_out[ijk]+=2.0*func_in[ijk1]*2.0;

                ijk1=(j1+1)*nx1+(i1-1);
                func_out[ijk]+=func_in[ijk1]*2.0;

                ijk1=(j1+1)*nx1+(i1+1);
                func_out[ijk]+=func_in[ijk1]*2.0;
            }

        }
        else if(j==ny-1)
        {
            if(i!=0&&i!=nx-1)
            {
                ijk1=j1*nx1+i1;
                func_out[ijk]+=4.0*func_in[ijk1];

                ijk1=j1*nx1+(i1-1);
                func_out[ijk]+=2.0*func_in[ijk1];

                ijk1=j1*nx1+(i1+1);
                func_out[ijk]+=2.0*func_in[ijk1];

                ijk1=(j1-1)*nx1+i1;
                func_out[ijk]+=2.0*func_in[ijk1];

                ijk1=(j1-1)*nx1+(i1-1);
                func_out[ijk]+=func_in[ijk1];

                ijk1=(j1-1)*nx1+(i1+1);
                func_out[ijk]+=func_in[ijk1];
            }
        }
        else
        {
            ijk1=j1*nx1+i1;
            func_out[ijk]+=4.0*func_in[ijk1];

            ijk1=j1*nx1+(i1-1);
            func_out[ijk]+=2.0*func_in[ijk1];

            ijk1=j1*nx1+(i1+1);
            func_out[ijk]+=2.0*func_in[ijk1];

            ijk1=(j1-1)*nx1+i1;
            func_out[ijk]+=2.0*func_in[ijk1];

            ijk1=(j1+1)*nx1+i1;
            func_out[ijk]+=2.0*func_in[ijk1];

            ijk1=(j1-1)*nx1+(i1-1);
            func_out[ijk]+=func_in[ijk1];

            ijk1=(j1-1)*nx1+(i1+1);
            func_out[ijk]+=func_in[ijk1];

            ijk1=(j1+1)*nx1+(i1-1);
            func_out[ijk]+=func_in[ijk1];

            ijk1=(j1+1)*nx1+(i1+1);
            func_out[ijk]+=func_in[ijk1];
        }

        func_out[ijk]/=16.0;

    }

}





void MG_Prolongate_2h_to_h(int nx,int ny,double *f_in,double *f_out)  // bilinear iterpolation //  P43
{
    int i,j,ijk;
    int i1,j1,ijk1;
    int nx1,ny1,nxy1;

    int nxy;


    nxy=nx*ny;

    nx1=(nx-1)/2+1;
    ny1=(ny-1)/2+1;
    nxy1=nx1*ny1;


    //count=0;


    for(j1=0;j1<ny1;j1++)for(i1=0;i1<nx1;i1++)  // original "2h" point //
    {
        ijk1=j1*nx1+i1;

        i=i1*2;
        j=j1*2;

        ijk=j*nx+i;

        func_out[ijk]=func_in[ijk1];

        //count+=1;
    }

    for(j=0;j<ny;j+=2)for(i=1;i<nx;i+=2)  // midpoint along i-line //
    {
        ijk=j*nx+i;

        func_out[ijk]=0.0;

        j1=j/2;

        i1=(i-1)/2;
        ijk1=j1*nx1+i1;
        func_out[ijk]+=func_in[ijk1];

        i1=(i+1)/2;
        ijk1=j1*nx1+i1;
        func_out[ijk]+=func_in[ijk1];

        func_out[ijk]*=0.5;

        //count+=1;
    }

    for(i=0;i<nx;i+=2)for(j=1;j<ny;j+=2)  // midpoint along j-line //
    {
        ijk=j*nx+i;

        func_out[ijk]=0.0;

        i1=i/2;

        j1=(j-1)/2;
        ijk1=j1*nx1+i1;
        func_out[ijk]+=func_in[ijk1];

        j1=(j+1)/2;
        ijk1=j1*nx1+i1;
        func_out[ijk]+=func_in[ijk1];

        func_out[ijk]*=0.5;

        //count+=1;
    }

    for(j=1;j<ny;j+=2)for(i=1;i<nx;i+=2)  // midpoint along diagonal line //
    {
        ijk=j*nx+i;

        func_out[ijk]=0.0;

        i1=(i-1)/2;
        j1=(j-1)/2;
        ijk1=j1*nx1+i1;
        func_out[ijk]+=func_in[ijk1];

        i1=(i+1)/2;
        j1=(j-1)/2;
        ijk1=j1*nx1+i1;
        func_out[ijk]+=func_in[ijk1];

        i1=(i-1)/2;
        j1=(j+1)/2;
        ijk1=j1*nx1+i1;
        func_out[ijk]+=func_in[ijk1];

        i1=(i+1)/2;
        j1=(j+1)/2;
        ijk1=j1*nx1+i1;
        func_out[ijk]+=func_in[ijk1];

        func_out[ijk]*=0.25;

        //count+=1;
    }

    //printf("count=%d\n",count); exit(0);

}



void MG_V_shape(int mg_order)
{
    int i, ijk;
    int Nx_var,Ny_var,Nxy_var;
    int cycle_MG;

    double *Residue;


    double err,diff;
    double *psi_old;


    psi_old=(double *)malloc(sizeof(double)*NxNyNz);



    cycle_MG=0;

    do
    {

        cycle_MG+=1;


        Nx_var=Nx;
        Ny_var=Ny;
        Nxy_var=Nx_var*Ny_var;
        MG_Parameter(Nx_var,Ny_var);

        //////////////////////// smoothing on the 1st level (forward) ///////////////////////
        Aij_Smooth=(double **)malloc(sizeof(double)*Nxy_var);
        for(ijk=0;ijk<Nxy_var;ijk++)
        {
            Aij_Smooth[ijk]=(double *)malloc(sizeof(double)*5);  // 2D case //

            for(i=0;i<5;i++)
            {
                Aij_Smooth[ijk][i]=0.0;  // clear //
            }
        }
        func_in=(double *)malloc(sizeof(double)*Nxy_var);
        func_out=(double *)malloc(sizeof(double)*Nxy_var);

        for(ijk=0;ijk<Nxy_var;ijk++)
        {
            func_in[ijk]=rho[ijk];

            func_out[ijk]=psi[ijk];  // initial guess //

            psi_old[ijk]=psi[ijk];
        }


        MG_get_Aij_Smooth(Nx_var,Ny_var,Aij_Smooth,func_in);

        //MG_Smooth_GS_RB(Nx_var,Ny_var,Aij_Smooth,func_in,func_out,MaxIT_Relax);
        MG_Smooth_GS(Nx_var,Ny_var,Aij_Smooth,func_in,func_out,MaxIT_Relax);



        for(ijk=0;ijk<Nxy_var;ijk++)
        {
            psi[ijk]=func_out[ijk];
        }


        /*
        //********* check psi **********
        fq=fopen("Data/check_psi.dat","w");
        for(j=0;j<Ny_var;j++)for(i=0;i<Nx_var;i++)
        {
            ijk=j*Nx_var+i;

            fprintf(fq,"%10.3e %10.3e %10.5e\n",rx[i],ry[j],psi[ijk]);
        }
        fclose(fq);
        printf("check psi over\n");
        //******************************
        */
      


        Residue=(double *)malloc(sizeof(double)*Nxy_var);

        MG_get_Residue(Nx_var,Ny_var,Aij_Smooth,func_in,func_out,Residue);

        /*
        //******** check residue *********
        fq=fopen("Data/check_residue.dat","w");

        for(j=0;j<Ny_var;j++)for(i=0;i<Nx_var;i++)
        {
            ijk=j*Nx_var+i;

            fprintf(fq,"%10.3e %10.3e %10.5e\n",rx[i],ry[j],Residue[ijk]);
        }
        fclose(fq);
        printf("check Residue over\n");
        //********************************
        */




        for(ijk=0;ijk<Nxy_var;ijk++)
        {
            func_in[ijk]=Residue[ijk];  // input for the restriction next //
        }

        for(ijk=0;ijk<Nxy_var;ijk++)
        {
            free(Aij_Smooth[ijk]);
        }
        free(Aij_Smooth);

        //free(func_in);
        free(func_out);
        free(Residue);




        //////////////////////// restriction "h to 2h" ///////////////////////
        Nx_var=(Nx_var-1)/2+1;
        Ny_var=(Ny_var-1)/2+1;
        Nxy_var=Nx_var*Ny_var;
        MG_Parameter(Nx_var,Ny_var);

        func_out=(double *)malloc(sizeof(double)*Nxy_var);

        MG_Restrict_h_to_2h(Nx_var,Ny_var,func_in,func_out);

        free(func_in);

        /*
        //******** check resitriction *********
        fq=fopen("Data/check_restriction.dat","w");

        for(j=0;j<Ny_var;j++)for(i=0;i<Nx_var;i++)
        {
            ijk=j*Nx_var+i;

            fprintf(fq,"%10.3e %10.3e %10.5e\n",rx[i],ry[j],func_out[ijk]);
        }
        fclose(fq);
        printf("check restriction over\n");
        //********************************
        */
        





        //////////////////////// smoothing on the 2ed level (forward) ///////////////////////

        func_in=(double *)malloc(sizeof(double)*Nxy_var);

        Aij_Smooth=(double **)malloc(sizeof(double)*Nxy_var);
        for(ijk=0;ijk<Nxy_var;ijk++)
        {
            Aij_Smooth[ijk]=(double *)malloc(sizeof(double)*5);  // 2D case //

            for(i=0;i<5;i++)
            {
                Aij_Smooth[ijk][i]=0.0;  // clear //
            }
        }

        for(ijk=0;ijk<Nxy_var;ijk++)
        {
            func_in[ijk]=func_out[ijk];
            func_out[ijk]=0.0;  // clear //
        }

        MG_get_Aij_Smooth(Nx_var,Ny_var,Aij_Smooth,func_in);

        MG_Smooth_GS_RB(Nx_var,Ny_var,Aij_Smooth,func_in,func_out,MaxIT_Relax);

        //MG_Smooth_GS(Nx_var,Ny_var,Aij_Smooth,func_in,func_out,MaxIT_Relax);


        /*
        //******** check delt_psi *********
        fq=fopen("Data/check_delt_psi(2h).dat","w");

        for(j=0;j<Ny_var;j++)for(i=0;i<Nx_var;i++)
        {
            ijk=j*Nx_var+i;

            fprintf(fq,"%10.3e %10.3e %10.5e\n",rx[i],ry[j],func_out[ijk]);
        }
        fclose(fq);
        printf("check delt_psi over\n");
        //********************************
        */
        




        //////////////////////// prolongation "2 to 1" ///////////////////////
        for(ijk=0;ijk<Nxy_var;ijk++)
        {
            func_in[ijk]=func_out[ijk];
        }
        free(func_out);

        for(ijk=0;ijk<Nxy_var;ijk++)
        {
            free(Aij_Smooth[ijk]);
        }
        free(Aij_Smooth);


        Nx_var=(Nx_var-1)*2+1;
        Ny_var=(Ny_var-1)*2+1;
        Nxy_var=Nx_var*Ny_var;
        MG_Parameter(Nx_var,Ny_var);

        func_out=(double *)malloc(sizeof(double)*Nxy_var);

        MG_Prolongate_2h_to_h(Nx_var,Ny_var,func_in,func_out);

        free(func_in);

        /*
        //******** check prolongation *********
        fq=fopen("Data/check_prolongation.dat","w");

        for(j=0;j<Ny_var;j++)for(i=0;i<Nx_var;i++)
        {
            ijk=j*Nx_var+i;

            fprintf(fq,"%10.3e %10.3e %10.5e\n",rx[i],ry[j],func_out[ijk]);
        }
        fclose(fq);
        printf("check prolongation over\n");
        //********************************
        */
        




        //////////////////////// update psi(h) (backward) ///////////////////////
        for(ijk=0;ijk<Nxy_var;ijk++)
        {
            psi[ijk]+=func_out[ijk];
        }
        free(func_out);





        //////////////////////// smoothing on the 1st level  (backward) ///////////////////////



        //////////////////////// calculate error ///////////////////////
        err=0.0;
        for(ijk=0;ijk<Nxy_var;ijk++)
        {
            diff=psi[ijk]-psi_old[ijk];
            diff=diff*diff;
            if(diff>err)err=diff;
        }
        err=sqrt(err);

        if(cycle_MG%10==0)printf("err=%10.5e\n",err);


    }while(err>err_Max&&cycle_MG<MaxCycl_MG);
 


    printf("MG_V_shape over\n");
    printf("cycle_MG=%d,err=%10.5e\n",cycle_MG,err);

    free(psi_old);

}