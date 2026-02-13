//-----------------------------------------------------------------------------
/*
   Universidade Federal de Uberlândia
   Faculdade de Matemática
   Projeto de IC
Data: 30/04/2025
Autor: Pedro Paulo Nogueira Mendonça e Rafael Figueiredo

Resolve a equação do calor 2D:

alfa * ( psi_xx + psi_yy ) = psi_t

em um domínio [0,Lx] x [0, Ly]
usando o método de diferenças finitas,
algorítimo de Thomas e ADI (alternating-direction implicit)
*/
//-----------------------------------------------------------------------------
// Bibliotecas do sistema

#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<string.h>

//-----------------------------------------------------------------------------

typedef struct {
  int **type;
  double **psi;
} StateField;

typedef struct {
  int Nx;
  int Ny;
  int Nt;
  double Lx;
  double Ly;
  double endtime;
} params_t;

params_t *params; // Informação global

//-----------------------------------------------------------------------------
// Macros

#define PI acos(-1.0)

#define POINT_INVALID 0
#define POINT_VALID 1
#define POINT_DIRICHLET 2 // p = cte
#define POINT_NEUMAN 4    // dp/dx = 0 || dp/dy = 0

#define TOL 1.0e-08 // Tolerância do critério de parada da resolução do sistema linear
#define ITMAX 1000  // Número máximo de iterações que o programa pode fazer
#define ALPHA 16 // Parâmetro da Equação do Calor

//-----------------------------------------------------------------------------

// Declaração de funções

StateField *SetDomain();
void Solver(StateField *field);
void write_vtk(StateField *field, int frame);
void printtype(int **type);
void printpsi(double **psi);
StateField *sf_alloc();
void freeField(StateField *field);
StateField *fieldCopy(StateField *field);

//-----------------------------------------------------------------------------

int main() {

  params = calloc(1, sizeof(params_t)); // Nx, Ny, Lx, Ly são parâmetros globais

  // Declaração das variáveis
  StateField *field;

  field = SetDomain();

  Solver(field);

  printtype(field->type);
  printpsi(field->psi);

  freeField(field);
  free(params);

  return 1;

}

//-----------------------------------------------------------------------------

StateField *SetDomain() { // Definindo domínio inicial

  StateField *field;

  params->Nx = 100;
  params->Ny = 100;
  params->Nt = 200;
  params->Lx = 60.; // Comprimento da chaminé
  params->Ly = 60.;
  params->endtime = 20.;

  double Lx_interno = 20.; // comprimento interno da chaminé
  double Ly_interno = 20.;

  field = sf_alloc();

  double x,y; // Coordenada dos pontos
  double dx,dy;

  dx = params->Lx / ( params->Nx-1.0 );
  dy = params->Ly / ( params->Ny-1.0 );

    for( int i = 0 ; i < params->Nx ; i++ ){
    x = i*dx;

        for( int j = 0 ; j < params->Ny ; j++ ){
            y = j*dy;

            if( i == 0 ){

                field->type[i][j] = POINT_DIRICHLET;
                field->psi[i][j] = 25.0;

           // } else if ( x >= 0.5 * ( params->Lx - Lx_interno ) && x <= 0.5 * ( params->Lx + Lx_interno ) &&
           //         y >= 0.5 * ( params->Ly - Ly_interno ) && y <= 0.5 * ( params->Ly + Ly_interno ) ) {

           //     field->type[i][j] = POINT_DIRICHLET;
           //     field->psi[i][j] = 300.;

            } else if( j == params->Ny - 1){

                field->type[i][j] = POINT_DIRICHLET;
                field->psi[i][j] = 100.0;

            }else if( i == params->Nx - 1 ){

                field->type[i][j] = POINT_DIRICHLET;
                field->psi[i][j] = 50.0;

            }else if( j == 0 ){

                field->type[i][j] = POINT_DIRICHLET;
                field->psi[i][j] = 0.0;

            }else {

                field->type[i][j] = POINT_VALID;
            }
        }
    }

  return field;
}

//-----------------------------------------------------------------------------

void Solver(StateField *field){

  StateField *field_temp; // field temporário

  double t = 0.0;
  double dx = (double) params->Lx / ( params->Nx - 1.0);
  double dy = (double) params->Ly / ( params->Ny - 1.0);
  double dt = (double) params->endtime / params->Nt;
  double sx = (double) (ALPHA * dt) / (2.0 * dx * dx );
  double sy = (double) (ALPHA * dt) / (2.0 * dy * dy );

  // Matrix step 1 params
  double a1 = - sy;
  double b1 = 2.0 * ( 1.0 + sy );
  double c1 = - sy;
  double r1[params->Ny - 1];

  // Matrix step 2 params
  double a2 = - sx;
  double b2 = 2.0 * ( 1.0 + sx );
  double c2 = - sx;
  double r2[params->Nx - 1];

  // Thomas algorithm params step 1
  double alfa1[params->Ny - 1];
  double beta1[params->Ny - 1];
  double gamma1[params->Ny - 1];
  double s1[params->Ny - 1];

  write_vtk(field, 0); // Salvar o campo inicial

  for( int i = 1 ; i < params->Ny - 1 ; i++){
    if(i == 1){
        beta1[i] = b1;
        gamma1[i] = c1 / beta1[i];
    } else{
        alfa1[i] = a1;
        beta1[i] = b1 - a1 * gamma1[i - 1];
        gamma1[i] = c1 / beta1[i];
    }
  }

  // Thomas algorithm params step 2
  double alfa2[params->Nx - 1];
  double beta2[params->Nx - 1];
  double gamma2[params->Nx - 1];
  double s2[params->Ny - 1];

  for( int i = 1 ; i < params->Nx - 1 ; i++){
    if(i == 1){
        beta2[i] = b2;
        gamma2[i] = c2 / beta2[i];
    } else{
        alfa2[i] = a2;
        beta2[i] = b2 - a2 * gamma2[i - 1];
        gamma2[i] = c2 / beta2[i];
    }
  }

  for( int k = 1; k < 2 * params->Nt ; k++ ){

    field_temp = fieldCopy(field);

    // STEP 1:
    if(k % 2 != 0){

        for( int i = 0 ; i < params->Nx ; i++ ){
          for( int j = 0 ; j < params->Ny; j++ ){

            if( field->type[i][j] & POINT_VALID){
                // Calc params Thomas
              if (j == 1){
                r1[j] = sy * field_temp->psi[i][j-1] + sx * field_temp->psi[i+1][j] + 2.0 * ( 1.0 - sx ) * field_temp->psi[i][j] + sx * field_temp->psi[i-1][j];
                s1[j] = r1[j] / beta1[j];
              } else if( j == params->Ny - 2){
                r1[j] = sy * field_temp->psi[i][j+1] + sx * field_temp->psi[i+1][j] + 2.0 * ( 1.0 - sx ) * field_temp->psi[i][j] + sx * field_temp->psi[i-1][j];
                s1[j] = (r1[j] - alfa1[j] * s1[j-1] ) / beta1[j];
              } else if(j != 0){
                r1[j] = sx * field_temp->psi[i+1][j] + 2.0 * ( 1.0 - sx ) * field_temp->psi[i][j] + sx * field_temp->psi[i-1][j];
                s1[j] = (r1[j] - alfa1[j] * s1[j-1] ) / beta1[j];
              }
            }
          }

          for( int j = params->Ny - 1; j >= 0 ; j-- ){

            if( field->type[i][j] & POINT_VALID){
            // Calc final result
              if (j == params->Ny - 2){
                field->psi[i][j] = s1[j];
              } else{
                field->psi[i][j] = s1[j] - gamma1[j] * field->psi[i][j+1];
              }
            }
          }
        }
	}

	//STEP 2:
    if(k % 2 == 0){
        for( int j = 0 ; j < params->Ny; j++ ){
          for( int i = 0 ; i < params->Nx; i++ ){
            if( field->type[i][j] & POINT_VALID){

                // Calc params Thomas
              if (i == 1){
                r2[i] = sx * field_temp->psi[i-1][j] + sy * field_temp->psi[i][j+1] + 2.0 * ( 1.0 - sy ) * field_temp->psi[i][j] + sy * field_temp->psi[i][j-1];
                s2[i] = r2[i] / beta2[i];
              } else if( i == params->Nx - 2){
                r2[i] = sx * field_temp->psi[i+1][j] + sy * field_temp->psi[i][j+1] + 2.0 * ( 1.0 - sy ) * field_temp->psi[i][j] + sy * field_temp->psi[i][j-1];
                s2[i] = (r2[i] - alfa2[i] * s2[i-1] ) / beta2[i];
              } else if( i != 0 ){
                r2[i] = sy * field_temp->psi[i][j+1] + 2.0 * ( 1.0 - sy ) * field_temp->psi[i][j] + sy * field_temp->psi[i][j-1];
                s2[i] = (r2[i] - alfa2[i] * s2[i-1] ) / beta2[i];
              }
            }
          }

          for( int i = params->Nx - 1; i >= 0 ; i-- ){

            if( field->type[i][j] & POINT_VALID){
                // Calc final result
              if (i == params->Nx - 2){
                field->psi[i][j] = s2[i];
              } else{
                field->psi[i][j] = s2[i] - gamma2[i] * field->psi[i+1][j];
              }
            }
          }
        }
	}
	freeField(field_temp);

	t = t + 0.5 * dt;
	if (k % 1 == 0) write_vtk(field, k/2);
  }

  printf("\nSimulação finalizada com sucesso.\n");

}

//-----------------------------------------------------------------------------

void write_vtk(StateField *field, int frame) {
  char filename[64];
  sprintf(filename, "output%04d.vtk", frame);

  FILE *fp = fopen(filename, "w");
  if (!fp) {
    perror("Erro ao abrir arquivo");
    exit(1);
  }

  fprintf(fp, "# vtk DataFile Version 2.0\n");
  fprintf(fp, "Heat equation solution\n");
  fprintf(fp, "ASCII\n");
  fprintf(fp, "DATASET STRUCTURED_POINTS\n");
  fprintf(fp, "DIMENSIONS %d %d 1\n", params->Nx, params->Ny);
  fprintf(fp, "ORIGIN 0 0 0\n");
  fprintf(fp, "SPACING %lf %lf 1.0\n", params->Lx/(params->Nx-1), params->Ly/(params->Ny-1));
  fprintf(fp, "POINT_DATA %d\n", params->Nx * params->Ny);
  fprintf(fp, "SCALARS Temperature float 1\n");
  fprintf(fp, "LOOKUP_TABLE default\n");

  for (int j = 0; j < params->Ny; j++) {
    for (int i = 0; i < params->Nx; i++) {
      fprintf(fp, "%f\n", field->psi[i][j]);
    }
  }

  fclose(fp);
}

//-----------------------------------------------------------------------------

void printtype(int **type){

  printf("\n\n");
  for( int j = params->Ny - 1 ; j >= 0 ; j--){
	for( int i = 0 ; i < params->Nx ; i++ ){
	  printf("%d ", type[i][j]);
	}
    printf("\n");
  }

  return;
}

//-----------------------------------------------------------------------------

void printpsi(double **psi){

  printf("\n\n");
  for( int j = params->Ny - 1 ; j >= 0 ; j--){
	for( int i = 0 ; i < params->Nx ; i++ ){
	  printf("%.2f ", psi[i][j]); // Endtime print
	}
    printf("\n");
  }

  return;
}

//-----------------------------------------------------------------------------

StateField *sf_alloc() {

  StateField *field = calloc(1, sizeof(StateField));

  field->type = calloc(params->Nx, sizeof(int*));
  field->psi = calloc(params->Nx, sizeof(double*));

  for ( int i = 0 ; i < params->Nx ; i++ ) {
	field->type[i] = calloc(params->Ny, sizeof(int));
	field->psi[i] = calloc(params->Ny, sizeof(double));
  }

  return field;

}

//-----------------------------------------------------------------------------

void freeField(StateField *field) {

  for( int i = 0 ; i < params->Nx ; i++){
    free(field->psi[i]);
    free(field->type[i]);
  }

  free(field->psi);
  free(field->type);

}

//-----------------------------------------------------------------------------

// Creates a copy of sf

StateField *fieldCopy(StateField *field) {

  StateField *field_new = calloc(1,sizeof(StateField));

  field_new = sf_alloc();

  for ( int i = 0 ; i < params->Nx ; i++ ) {
	memcpy(field_new->type[i], field->type[i], params->Ny * sizeof(int));
	memcpy(field_new->psi[i],  field->psi[i],  params->Ny * sizeof(double));
  }

return field_new;

}

//-----------------------------------------------------------------------------
