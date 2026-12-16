// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <assert.h>                   // for assert
#include <projection_ball.h>          // for ball_projection_jacobian
#include <projection_rolling_cone.h>  // for rolling_cone_projection_status_display
#include <stdio.h>                    // for printf

#include "math.h"           // for sqrt
#include "siconos_debug.h"  // for DEBUG_EXPR

#ifdef DEBUG_MESSAGES
#include "NumericsVector.h"
#endif

static double orthogonality(double* reaction, double* reaction_ori) {
  double ortho = 0.0;
  for (int i = 0; i < 5; i++) {
    ortho += (reaction_ori[i] - reaction[i]) * (reaction[i]);
  }
  return ortho;
}

static double compute_diff(double* reaction, double* reaction_again) {
  double diff = 0.0;
  for (int i = 0; i < 5; i++) {
    diff += (reaction_again[i] - reaction[i]) * (reaction_again[i] - reaction[i]);
  }
  return sqrt(diff);
}

static int test_projection(double* reaction, double mu, double mur) {
  printf("################################ \n");
  printf("start test \n");
  printf("################################ \n");
  unsigned int status;
  unsigned int status_again;
  double reaction_ori[5];
  double reaction_again[5];
  double ortho = 0.0, diff = 0.0;
  DEBUG_EXPR(NV_display(reaction, 5););

  for (int i = 0; i < 5; i++) reaction_ori[i] = reaction[i];
  status = rolling_cone_projection(reaction, mu, mur);
  DEBUG_EXPR(NV_display(reaction, 5););
  rolling_cone_projection_status_display(status);
  ortho = orthogonality(reaction, reaction_ori);
  printf("ortho = %f\n", ortho);
  assert(ortho < 1e-14);

  for (int i = 0; i < 5; i++) reaction_again[i] = reaction[i];
  status_again = rolling_cone_projection(reaction_again, mu, mur);
  DEBUG_EXPR(NV_display(reaction_again, 5););
  rolling_cone_projection_status_display(status_again);
  diff = compute_diff(reaction, reaction_again);
  printf("diff = %f\n", diff);
  assert(diff < 1e-14);

  return status;
}
int main(void) {
  int info = 0;
  unsigned int status;
  double reaction[5];
  double mu = 1.0, mur = 1.0;

  reaction[0] = 1.0;
  reaction[1] = 0.0;
  reaction[2] = 0.0;
  reaction[3] = 0.0;
  reaction[4] = 0.0;

  status = test_projection(reaction, mu, mur);
  if (status != ROLLING_CONE_PROJECTION_INSIDE) {
    info += 1;
  }
  reaction[0] = -1.0;
  reaction[1] = 0.5;
  reaction[2] = 0.0;
  reaction[3] = 0.5;
  reaction[4] = 0.0;
  status = test_projection(reaction, mu, mur);
  if (status != ROLLING_CONE_PROJECTION_POLAR) {
    info += 1;
  }

  reaction[0] = 1.0;
  reaction[1] = 2.0;
  reaction[2] = 0.0;
  reaction[3] = 0.0;
  reaction[4] = 0.0;
  status = test_projection(reaction, mu, mur);
  if (status != ROLLING_CONE_PROJECTION_BOUNDARY_FRICTION) {
    info += 1;
  }

  reaction[0] = 1.0;
  reaction[1] = 0.0;
  reaction[2] = 0.0;
  reaction[3] = 2.0;
  reaction[4] = 0.0;
  status = test_projection(reaction, mu, mur);
  if (status != ROLLING_CONE_PROJECTION_BOUNDARY_ROLLING) {
    info += 1;
  }

  reaction[0] = 1.0;
  reaction[1] = 2.0;
  reaction[2] = 0.0;
  reaction[3] = 2.0;
  reaction[4] = 0.0;
  status = test_projection(reaction, mu, mur);
  if (status != ROLLING_CONE_PROJECTION_BOUNDARY_FRICTION_ROLLING) {
    info += 1;
  }

  reaction[0] = 1.0;
  reaction[1] = 2.0;
  reaction[2] = 1.0;
  reaction[3] = 2.0;
  reaction[4] = 1.0;
  status = test_projection(reaction, mu, mur);
  if (status != ROLLING_CONE_PROJECTION_BOUNDARY_FRICTION_ROLLING) {
    info += 1;
  }

  /* zero radius: the projection on {0} is constant, its Jacobian is 0, also at x = 0 (it was
     I there, and the tangential block of the cylinder too) */
  {
    double x[3] = {0.0, 0.0, 0.0}, J[9];
    ball_projection_jacobian(J, x, 3, 0.0);
    for (int k = 0; k < 9; k++)
      if (J[k] != 0.0) info += 1;
    x[0] = 2.0;
    cylinder_projection_jacobian(J, x, 3, 0.0);
    for (int k = 0; k < 9; k++)
      if (J[k] != (k == 0 ? 1.0 : 0.0)) info += 1;
    /* positive radius, point inside: identity */
    x[0] = 0.0;
    ball_projection_jacobian(J, x, 3, 1.0);
    for (int k = 0; k < 9; k++)
      if (J[k] != ((k % 4 == 0) ? 1.0 : 0.0)) info += 1;
    printf("zero-radius ball/cylinder Jacobians: %s\n", info ? "wrong" : "ok");
  }

  return info;
}
