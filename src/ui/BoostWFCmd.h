////////////////////////////////////////////////////////////////////////////////
//
// This program is free software; you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation; either version 3 of the License, or
// (at your option) any later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <http://www.gnu.org/licenses/>.
//
////////////////////////////////////////////////////////////////////////////////
//
// BoostWFCmd.h
//
////////////////////////////////////////////////////////////////////////////////

#include <config.h>

#ifndef BOOST_WF_CMD_H
#define BOOST_WF_CMD_H

#include <iostream>
#include <iomanip>
#include <sstream>
#include <cmath>
#include <ui/UserInterface.h>
#include <qball/Sample.h>
#include <qball/Unit.h>
#include <qball/Messages.h>
#include <qball/SlaterDet.h>

// boost_wf: at the start of RT-TDDFT, give to the electrons of a moving atom
// (projectile) the velocity v of its nucleus: the states localized around the
// atom are multiplied by exp(i v.(r-R)). See SlaterDet::boost_wf.
class BoostWFCmd : public Cmd
{
  public:

  Sample *s;

  BoostWFCmd(Sample *sample) : s(sample) {};

  char const*name(void) const { return "boost_wf"; }
  char const*help_msg(void) const
  {
    return
    "\n boost_wf\n\n"
    " syntax: boost_wf atom_name radius [bohr|angstrom]\n\n"
    "   The boost_wf command gives to the electrons of a moving atom the\n"
    "   velocity v of its nucleus (set with atomicvelocity in the atom\n"
    "   command): the states localized within radius of the atom are\n"
    "   multiplied by exp(i v.(r-R)). Use it after the ground state and\n"
    "   before the RT-TDDFT run (atoms_dyn IMPULSIVE, traveling_pseudo ON),\n"
    "   for example for a projectile atom colliding with another atom.\n"
    "   - v must be a reciprocal lattice vector (v.a_i/2pi integer for each\n"
    "     cell vector a_i), so that the phase fits the cell;\n"
    "   - occupied states with more than 90% of their weight inside the\n"
    "     sphere are boosted, those with less than 10% are not, the others\n"
    "     stop the program; empty states are never boosted;\n"
    "   - use set wf_diag T in the ground state, so that each state sits on\n"
    "     one atom;\n"
    "   - requires force_complex_wf ON, Gamma point only, nspin 1 and\n"
    "     norm-conserving pseudopotentials.\n"
    "   The total energy rises by N v^2/2, N being the number of boosted\n"
    "   electrons.\n\n";
  }

  int action(int argc, char **argv)
  {
    if ( argc != 3 && argc != 4 )
    {
      ui->error("use: boost_wf atom_name radius [bohr|angstrom]");
      return 1;
    }

    // atom, its velocity and position
    const string atom_name = argv[1];
    Atom *atom = s->atoms.findAtom(atom_name);
    if ( atom == 0 )
    {
      ui->error("boost_wf: unknown atom " + atom_name);
      return 1;
    }
    const D3vector v = atom->velocity();
    const D3vector center = atom->position();
    if ( length(v) == 0.0 )
    {
      ui->error("boost_wf: atom " + atom_name + " has zero velocity");
      return 1;
    }

    const string unit_name = ( argc == 4 ) ? argv[3] : "bohr";
    Unit len_unit(Dimensions::length, unit_name);
    if ( !len_unit.exists() )
    {
      ui->error("boost_wf: unknown length unit " + unit_name);
      return 1;
    }
    const double radius = len_unit.to_atomic(atof(argv[2]));

    // conditions of use
    const UnitCell& cell = s->wf.cell();
    if ( s->wf.nspin() != 1 )
      Messages::fatal("boost_wf: only nspin 1 is supported");
    if ( s->wf.nkp() != 1 || length(s->wf.kpoint(0)) != 0.0 )
      Messages::fatal("boost_wf: only the Gamma point is supported");
    if ( !s->wf.force_complex_set() )
      Messages::fatal("boost_wf: the wave functions must be complex: set force_complex_wf ON before the ground state");
    if ( s->wf.phase_real_set() )
      Messages::fatal("boost_wf: wf_phase_real would remove the boost, do not use them together");
    if ( s->ctrl.ultrasoft )
      Messages::fatal("boost_wf: only norm-conserving pseudopotentials are supported");
    double bmax = 0.0;
    for ( int l = 0; l < 3; l++ )
      bmax = max(bmax, length(cell.b(l)));
    const double radius_max = M_PI / bmax; // half the smallest width of the cell
    if ( radius <= 0.0 || radius >= radius_max )
    {
      ostringstream msg;
      msg << "boost_wf: the radius must be positive and smaller than half the"
          << " smallest width of the cell, " << radius_max << " bohr";
      Messages::fatal(msg.str());
    }

    // v must be a reciprocal lattice vector: v.a_l = 2 pi n_l with n_l integer.
    // The phase uses the exact reciprocal lattice vector g0 = sum_l n_l b_l.
    D3vector g0(0.0,0.0,0.0);
    bool fits = true;
    ostringstream advice;
    for ( int l = 0; l < 3; l++ )
    {
      const double nl = v * cell.a(l) / ( 2.0 * M_PI );
      const double nl_round = round(nl);
      g0 = g0 + nl_round * cell.b(l);
      if ( fabs(nl - nl_round) > 1.e-4 )
      {
        fits = false;
        const double alength = length(cell.a(l));
        if ( !advice.str().empty() ) advice << ";";
        advice << " cell vector " << l+1 << ": v.a/2pi = " << nl << ", its length "
               << alength << " bohr should be changed to ";
        if ( floor(nl) != 0.0 )
          advice << alength * floor(nl) / nl << " or ";
        advice << alength * ceil(nl) / nl << " bohr";
      }
    }
    if ( !fits )
      Messages::fatal("boost_wf: the velocity of " + atom_name + " does not fit the cell"
                      " (exp(i v.r) is not periodic):" + advice.str());

    // warnings
    for ( int is = 0; is < s->atoms.atom_list.size(); is++ )
    {
      for ( int ia = 0; ia < s->atoms.atom_list[is].size(); ia++ )
      {
        Atom *other = s->atoms.atom_list[is][ia];
        if ( other == atom ) continue;
        // distance to the nearest periodic image
        const D3vector d0 = other->position() - center;
        D3vector d(0.0,0.0,0.0);
        for ( int l = 0; l < 3; l++ )
        {
          double sl = d0 * cell.b(l) / ( 2.0 * M_PI );
          sl -= round(sl);
          d = d + sl * cell.a(l);
        }
        if ( length(d) < 2.0 * radius && ui->oncoutpe() )
          cout << "<WARNING> boost_wf: atom " << other->name() << " is at "
               << length(d) << " bohr from " << atom_name
               << ", less than twice the radius </WARNING>" << endl;
      }
    }
    if ( !s->ctrl.traveling_pseudo && ui->oncoutpe() )
      cout << "<WARNING> boost_wf: traveling_pseudo is OFF: the nonlocal pseudopotential"
           << " of the moving atom will not move with its electrons"
           << " (set traveling_pseudo ON before boost_wf) </WARNING>" << endl;

    if ( ui->oncoutpe() )
    {
      cout << setprecision(8) << fixed;
      cout << "<boost_wf atom=\"" << atom_name << "\" radius=\"" << radius << "\">" << endl
           << "  atom velocity:                      " << v << endl
           << "  boost (reciprocal lattice vector):  " << g0 << endl;
    }

    const double nel_boosted = s->wf.boost_wf(g0,center,radius);

    // the Hamiltonian of RT-TDDFT is built from hamil_wf, if it exists already
    if ( s->hamil_wf != 0 && s->hamil_wf != &(s->wf) )
      s->hamil_wf->sd(0,0)->c() = s->wf.sd(0,0)->c();

    if ( ui->oncoutpe() )
    {
      cout << setprecision(8) << fixed
           << "  <boost_wf_nel> " << nel_boosted << " </boost_wf_nel>" << endl
           << "  <boost_wf_energy> " << 0.5 * nel_boosted * ( g0 * g0 )
           << " </boost_wf_energy> (expected rise of the total energy, Ha)" << endl
           << "</boost_wf>" << endl;
    }

    return 0;
  }
};
#endif
