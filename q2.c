/**
   @Program : q2.c
   @Note    : 
   @Compilation : gcc q2.c -L/Data/.gsl-2.2.1/lib/ -lgsl -lgslcblas -lm

   Here various things are calculated from a dump trajectory of gel.
   ii) q2 BOP
   
   execution: ./a.out N iframe

**/

#include<stdio.h>
#include<math.h>
#include<stdlib.h>
#include<string.h>

#include<gsl/gsl_sf_legendre.h>
#include<gsl/gsl_math.h>
#include<gsl/gsl_sf_coupling.h>
#include<gsl/gsl_sf_log.h>

#define l 2
#define mtot (2*l+1)

#define binwidth 0.00001
#define binsize 1000
#define binof 1.2
#define tolerance 0.00001

#define maxNN 64

#define e0str "10"
#define str "e0-10_S0-1_B-0.01"




void load_frame(int N,FILE **fp, int iframe, double *L,double *tild, double ***xyz, int **type){

  int i,id, itype,tstep; double t,Li,Lf,x_cor,y_cor,z_cor,vx,vy,vz;

  //FILE **fp=fopen(FILEname,"r");;
  
  rewind(*fp);
  int frame_read=0;
  //Skip frist (iframe-1) frame data
  for(i=0;i<iframe*(N+9);i++)fscanf(*fp,"%*[^\n]\n");
  while (frame_read<1){
    fscanf(*fp,"%*[^\n]\n");
    fscanf(*fp,"%d\n",&tstep);
    printf("time step=%d\n",tstep);
    for(i=0;i<3;i++)fscanf(*fp,"%*[^\n]\n");
    fscanf(*fp,"%*f %*f %lf\n",&t);*tild=t;
    fscanf(*fp,"%lf %lf %*f\n",&Li,&Lf);(*L)=Lf-Li;

    for(i=0;i<2;i++)fscanf(*fp,"%*[^\n]\n");
    for(i=0;i<N;i++){
      fscanf(*fp,"%d %d %lf %lf %lf %lf %lf %lf\n",&id,&itype,&x_cor,&y_cor,&z_cor,&vx,&vy,&vz);
      id-=1;
      (*xyz)[id][0]=x_cor;
      (*xyz)[id][1]=y_cor;
      (*xyz)[id][2]=z_cor;
      (*type)[id]=itype;
    }
    frame_read++;
  }
  
  printf("loaded\n");


}

int delta(int i, int j){
  int value;
  if(i==j) value=1;
  else value=0;
  return value;
}

#include <gsl/gsl_linalg.h>
void inverse (double *a_data, double *b_data){
     
     double inva[9];
     int s, i, j;
     
     gsl_matrix_view m
          = gsl_matrix_view_array(a_data, 3, 3);
     gsl_matrix_view inv
          = gsl_matrix_view_array(inva,3,3);
     gsl_permutation * p = gsl_permutation_alloc (3);
 
     gsl_linalg_LU_decomp (&m.matrix, p, &s);    
     gsl_linalg_LU_invert (&m.matrix, p, &inv.matrix);
     for (i = 0; i < 3; ++i)
       for (j = 0; j < 3; ++j)
	 b_data[i*3+j]=gsl_matrix_get(&inv.matrix,i,j);
     gsl_permutation_free (p);
     //return 0;
     }



int main(int argc, char *argv[])     
{
  FILE *fp,*fp1;
  static char FILE[1024],FILE1[1024],ifile[1024];
  static double L,iL;
  static int N;  
  static long i,j,k,m;
  static double gmax,t;
  
  static double charge,x_cor,y_cor,z_cor,vx,vy,vz,tild,tild0,tild1,tildp;
  static double xr,yr,zr;
  static int iframe,id,itype,nx,ny,nz;
  static char char_dummy[100];
  static float dummy_float;
  
  static double Li,Lf,dr,delx;

      
 
  static double X[3][3],Y[3][3],Yinv[3][3],epsilon[3][3];
  static double a_data[9],b_data[9];
  static int ipart,ineighbour,ilist;
  static double dx1,dx2;
  static double D2,sumj,tot_neighbour,totD2;
  
  static float findex;  
  static int index;  
  static double bincount[binsize],tot_count;
  
  static double normalbincount[1000000];
  for(i=0;i<1000000;i++)normalbincount[i]=0;
    
  static float Rc=1.568;
  
  static int mincycle,maxcycle,maxset,minset;
  static int  icycle, tstep;


  //--------------------------------------------------------------------
  
  static double qBarL_R[mtot],qBarL_I[mtot],cosTheta,phi,neighbourcount;
  static double qloc,localQ,temp;
  static int type1; // type1=1 for A and type2=2 for B particle.
  //====================================================================
    
  
  if(argc>1){
    N=atof(argv[1]);
    iframe=atof(argv[2]);
   
    
    //frame+del_frame<tot_frame
  }
  else {
    printf("Give N and iframe as arguments\n");
    return 0;
  }
  
  char command[128];
  sprintf(command, "mkdir -p %s",str);
  system(command);
  



  
    //--------------------------------------------------------------------
    //=================defining various array ============================
    double **xyz_1;
      
    
    xyz_1=malloc(N*sizeof(double *));
    
    for(j=0;j<N;j++){
          xyz_1[j]=malloc(3*sizeof(double));
    }
    
    for(j=0;j<N;j++)
      for(k=0;k<3;k++){
	xyz_1[j][k]=0.0;
      }
    
    
    int *type;
    type=malloc(N*sizeof(int));

    
    int **neighbourLIST1;
    neighbourLIST1=malloc(N*sizeof(int *));
    for(j=0;j<N;j++)neighbourLIST1[j]=malloc(maxNN*sizeof(int));
    int *nlist1;
    nlist1=malloc(N*sizeof(int));


    double *qlocNarray;
    qlocNarray=malloc(N*sizeof(double));
    for(i=0;i<N;i++)qlocNarray[i]=0;

    


    double **neighbourLIST_dr1;
    neighbourLIST_dr1=malloc(N*sizeof(double *));
    for(j=0;j<N;j++)neighbourLIST_dr1[j]=malloc(maxNN*sizeof(double));
    double ***neighbourLIST_dx1;
    neighbourLIST_dx1=malloc(N*sizeof(double **));
    for(i=0;i<N;i++){
      neighbourLIST_dx1[i]=malloc(maxNN*sizeof(double *));
      for(j=0;j<maxNN;j++)neighbourLIST_dx1[i][j]=malloc(3*sizeof(double));
    }
    //-------------------------------------------------------------------
    


    
    sprintf(FILE,"../../../LAMMPS_script/data/set1/Data_full_e0-10_S0-1_B-0.01_steps-100000.dump");
    fp=fopen(FILE,"r");
    printf("file open %s\n",FILE);
    

    
    load_frame(N,&fp,iframe,&L,&tild1,&xyz_1,&type);

        
    fclose(fp);
    
    iL=1.0/L;
    
    exit;
      //==========Transform co-ordinate to wrapped one========== 
      for(i=0;i<N;i++){
	for(j=0;j<3;j++){

	 while(xyz_1[i][j]<0)xyz_1[i][j]+=L;
	 while(xyz_1[i][j]>L)xyz_1[i][j]-=L;

	 
	}
      }
      //========================================================= 


      //printf("N=%d L=%e tild0=%e tild1=%e\n",N,L,tild0,tild1);
     



        //========== Get the neighbour list of frame 1 ======================/
      // We getting this only for shortest path caluclation, no dr required.
      for(i=0;i<N;i++)nlist1[i]=0;
      
      for(ipart=0;ipart<N-1;ipart++){
	
	for(ineighbour=ipart+1;ineighbour<N;ineighbour++){

  	  xr=xyz_1[ipart][0]-xyz_1[ineighbour][0];
  	  yr=xyz_1[ipart][1]-xyz_1[ineighbour][1];
  	  zr=xyz_1[ipart][2]-xyz_1[ineighbour][2];

	  xr=xr-tild1*round(yr*iL);
  	  xr=xr-L*round(xr*iL);
  	  yr=yr-L*round(yr*iL);
  	  zr=zr-L*round(zr*iL);
  	  dr=sqrt(xr*xr+yr*yr+zr*zr);
	  
	  //if(dr<Rc[type[ipart]][type[ineighbour]]){
	  Rc=(0.88+(type[ipart]-1)*0.02+(type[ineighbour]-1)*0.02)*1.4;
	  if(dr<Rc){
	    
	    //storing the distance for q2 calculation
	    neighbourLIST_dr1[ipart][nlist1[ipart]]=dr;
	    neighbourLIST_dr1[ineighbour][nlist1[ineighbour]]=dr;
	    neighbourLIST_dx1[ipart][nlist1[ipart]][0]=xr;
	    neighbourLIST_dx1[ipart][nlist1[ipart]][1]=yr;
	    neighbourLIST_dx1[ipart][nlist1[ipart]][2]=zr;
	    neighbourLIST_dx1[ineighbour][nlist1[ineighbour]][0]=xr;
	    neighbourLIST_dx1[ineighbour][nlist1[ineighbour]][1]=yr;
	    neighbourLIST_dx1[ineighbour][nlist1[ineighbour]][2]=zr;


	    
	    neighbourLIST1[ipart][nlist1[ipart]++]=ineighbour;
	    neighbourLIST1[ineighbour][nlist1[ineighbour]++]=ipart;
	    if(nlist1[ineighbour]>maxNN || nlist1[ipart]> maxNN){
		printf("nlist exeeds maxNN, increase maxNN\n");
		return(0);
	      }
	  }
	}
      }
      //========================================================= 

     
      
      	//======================================================
	//                q2 calculation 
	//======================================================

      
      
      //Ntype=0;
      localQ=0;
      
      for(i=0;i<N;i++){
	//if(TYPE[i]==type1){
	//Ntype++;
	//printf("partile=%d\n",i);
	neighbourcount=0;
	for(m=0;m<mtot;m++){
	  qBarL_R[m]=0.0;
	  qBarL_I[m]=0.0;
	}
	qloc=0;
	
	for(j=0;j<nlist1[i];j++){
	  
	  xr=neighbourLIST_dx1[i][j][0];
	  yr=neighbourLIST_dx1[i][j][1];
	  zr=neighbourLIST_dx1[i][j][2];
	  dr=neighbourLIST_dr1[i][j];
	  
	  
	  neighbourcount++;
	  cosTheta=(zr/dr);   
	  if(xr == 0. && yr == 0.)phi=0.;
	  else {
	    phi=atan2(yr,xr);
	    
	  }
	  for(m=0;m<=l;m++) {
	    qBarL_R[m]+=gsl_sf_legendre_sphPlm(l,m,cosTheta)*cos(m*phi);
	    qBarL_I[m]+=gsl_sf_legendre_sphPlm(l,m,cosTheta)*sin(m*phi);
	  }
	  for(m=1;m<=l;m++) {
	    qBarL_R[m+l]+=gsl_sf_legendre_sphPlm(l,m,cosTheta)*cos(-m*phi)*pow(-1,m);
	    qBarL_I[m+l]+=gsl_sf_legendre_sphPlm(l,m,cosTheta)*sin(-m*phi)*pow(-1,m);
	  }
	  
	      //}// if<rc
	    //}//if i!=j
	}//j loop
	//==================  calculation done over neighbour ====================
	
	for(m=0;m<2*l+1;m++) {
	  if(neighbourcount!=0) {
	    qBarL_R[m]/=(1.0*nlist1[i]);//neighbourcount;
	    qBarL_I[m]/=(1.0*nlist1[i]);//neighbourcount;
	  }
	}
	
	for(m=0;m<mtot;m++) {
	  qBarL_R[m]=(qBarL_R[m]*qBarL_R[m])+(qBarL_I[m]*qBarL_I[m]); // square of mod??
	  qloc+=qBarL_R[m];
	}
        temp = qloc*(4.*M_PI/(2.*l+1));
	qloc=sqrt(temp);
	//printf("particle=%d qloc=%e\n",i,qloc);
	localQ+=qloc;

	qlocNarray[i]=qloc;

	//if((int)neighbourcount==0)printf("i=%d nn=%e\n",i,neighbourcount);
	//fprintf(fpsb,"%e %e\n",qloc,neighbourcount);
	//fflush(fpsb);
	
	
	//}//if type match
      }//iloop
      

      //==========================================================
      
      
    
      
	sprintf(FILE,"%s/q2_frame%d.dat",str,iframe);
	fp=fopen(FILE,"w");
	for(i=0;i<N;i++){
	  fprintf(fp,"%f\n",qlocNarray[i]);
	}
	fclose(fp);


	
 free(xyz_1);
 
    
    return 0;
} //end main





