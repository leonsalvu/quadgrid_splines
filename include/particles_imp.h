#ifndef PARTICLES_IMP_H
#define PARTICLES_IMP_H
#include "counter.h"
//#include "particles.h"

template<typename str>
void
particles_t::p2g
(std::map<std::string, std::vector<double>> & vars,
 std::initializer_list<str> const & pvarnames,
 std::initializer_list<str> const & gvarnames,
 bool apply_mass) const {
  using strlist = std::initializer_list<str> const &;
  p2g<strlist, strlist>
    (vars, pvarnames, gvarnames, apply_mass);
}

template<typename GT, typename PT>
void
particles_t::p2g
(std::map<std::string, std::vector<double>> & vars,
 PT const & pvarnames,
 GT const & gvarnames,
 bool apply_mass) const {

  using idx_t = quadgrid_t<std::vector<double>>::idx_t;
  const std::size_t nvars = std::size (gvarnames);
  const idx_t nodes_per_cell = grid.nodes_per_cell ();

  // Pointers to the fields to be mapped: the lookup by name in the maps is slow,
  // so it is done here once and not for each particle
  std::vector<std::vector<double> *> gvar_ptrs (nvars);
  std::vector<std::vector<double> const *> dprop_ptrs (nvars);
  for (std::size_t ivar = 0; ivar < nvars; ++ivar) {
    gvar_ptrs[ivar] = &vars.at (getkey (gvarnames, ivar));
    dprop_ptrs[ivar] = &dprops.at (getkey (pvarnames, ivar));
  }

  std::vector<double> N (nodes_per_cell);    // basis functions in the particle position
  std::vector<idx_t> inode_glob (nodes_per_cell);  // global indices of the cell nodes

  for (idx_t ip = 0; ip < this->num_particles; ++ip) {
    const auto & icell = grid[ptcl_to_grd[ip]];
    icell.shp_all (x[ip], y[ip], N);
    icell.gt_all (inode_glob);

    // N and inode_glob do not depend on the field
    for (std::size_t ivar = 0; ivar < nvars; ++ivar) {
      auto & gvar = *gvar_ptrs[ivar];
      auto const & dprop = *dprop_ptrs[ivar];
      for (idx_t inode = 0; inode < nodes_per_cell; ++inode)
        gvar[inode_glob[inode]] += N[inode] * dprop[ip];
    }
  }

  if (apply_mass) {
    if (M.size () != static_cast<std::size_t> (grid.num_global_nodes ()))
      std::cerr << "Mass matrix has wrong size, call build_mass ()" << std::endl;

    for (std::size_t ivar = 0; ivar < std::size (gvarnames); ++ivar) {
      auto & gvar = vars.at (getkey (gvarnames, ivar));
      for (std::size_t ii = 0; ii < M.size (); ++ii)
        gvar[ii] /= M[ii];
    }
  }
}


template<typename str>
void
particles_t::p2gd
(std::map<std::string, std::vector<double>> & vars,
 std::initializer_list<str> const & pxvarnames,
 std::initializer_list<str> const & pyvarnames,
 std::string const &area,
 std::initializer_list<str> const & gvarnames,
 bool apply_mass) const {
  using strlist = std::initializer_list<str> const &;
  p2gd<strlist, strlist>
    (vars, pxvarnames, pyvarnames, area, gvarnames, apply_mass);
}


template<typename GT, typename PT>
void
particles_t::p2gd
(std::map<std::string, std::vector<double>> & vars,
 PT const & pxvarnames,
 PT const & pyvarnames,
 std::string const &area,
 GT const & gvarnames,
 bool apply_mass) const {

  using idx_t = quadgrid_t<std::vector<double>>::idx_t;
  const std::size_t nvars = std::size (gvarnames);
  const idx_t nodes_per_cell = grid.nodes_per_cell ();

  // Pointers to the fields to be mapped: the lookup by name in the maps is slow,
  // so it is done here once and not for each particle
  std::vector<std::vector<double> *> gvar_ptrs (nvars);
  std::vector<std::vector<double> const *> dpropx_ptrs (nvars), dpropy_ptrs (nvars);
  for (std::size_t ivar = 0; ivar < nvars; ++ivar) {
    gvar_ptrs[ivar] = &vars.at (getkey (gvarnames, ivar));
    dpropx_ptrs[ivar] = &dprops.at (getkey (pxvarnames, ivar));
    dpropy_ptrs[ivar] = &dprops.at (getkey (pyvarnames, ivar));
  }
  auto const & dproparea = dprops.at (area);

  std::vector<double> Nx (nodes_per_cell), Ny (nodes_per_cell);  // basis function gradients in the particle position
  std::vector<idx_t> inode_glob (nodes_per_cell);  // global indices of the cell nodes

  for (idx_t ip = 0; ip < this->num_particles; ++ip) {
    const auto & icell = grid[ptcl_to_grd[ip]];
    icell.shg_all (x[ip], y[ip], Nx, Ny);
    icell.gt_all (inode_glob);

    for (std::size_t ivar = 0; ivar < nvars; ++ivar) {
      auto & gvar = *gvar_ptrs[ivar];
      auto const & dpropx = *dpropx_ptrs[ivar];
      auto const & dpropy = *dpropy_ptrs[ivar];
      for (idx_t inode = 0; inode < nodes_per_cell; ++inode)
        gvar[inode_glob[inode]] += (Nx[inode] * dpropx[ip] + Ny[inode] * dpropy[ip]) * dproparea[ip];
    }
  }

  if (apply_mass) {
    if (M.size () != static_cast<std::size_t> (grid.num_global_nodes ()))
      std::cerr << "Mass matrix has wrong size, call build_mass ()" << std::endl;

    for (std::size_t ivar = 0; ivar < std::size (gvarnames); ++ivar) {
      auto & gvar = vars.at (getkey (gvarnames, ivar));
      for (std::size_t ii = 0; ii < M.size (); ++ii)
        gvar[ii] /= M[ii];
    }
  }
}

template<typename str>
void
particles_t::g2p
(const std::map<std::string, std::vector<double>> & vars,
 std::initializer_list<str> const & gvarnames,
 std::initializer_list<str> const & pvarnames,
 bool apply_mass) {
  using strlist = std::initializer_list<str> const &;
  g2p<strlist, strlist> (vars, gvarnames, pvarnames, apply_mass);
}


// Meglio rifarlo con input dprop e icell così ha già tutte le info

// //! @brief Template class for the implementation
// //! of the `g2p` method.
// template<typename GVAR_t, typename PVAR_t, typename P2C_t>
// class
// g2p_helper_t {

//   using idx_t = particles_t::idx_t;
//   const idx_t nodes_per_cell;
//   const PVAR_t x;
//   const PVAR_t y;
//   const GVAR_t gvar;
//   const P2C_t ptcl_to_grd;
//   const idx_t nrows;
//   const idx_t ncols;
//   const double hx;
//   const double hy;
//   PVAR_t dprop;

  
// public :

//   g2p_helper_t (const PVAR_t x_, const PVAR_t y_,
// 		const GVAR_t gvar_, const P2C_t ptcl_to_grd_, const idx_t nrows_, const idx_t ncols_,
// 		const double hx_, const double hy_, PVAR_t dprop_, const idx_t nodes_per_cell_)
//     : x(x_), y(y_), gvar(gvar_),
//       ptcl_to_grd(ptcl_to_grd_), nrows(nrows_), ncols(ncols_), hx(hx_), hy(hy_),
//       dprop(dprop_), nodes_per_cell(nodes_per_cell_) {};
  
//   void
//   operator() (idx_t ip) {
//     using qgt = quadgrid_t<GVAR_t>;
//     double N = 0.0;
//     auto xx = x[ip];
//     auto yy = y[ip];
//     auto r = qgt::gind2row (ptcl_to_grd[ip], nrows);
//     auto c = qgt::gind2col (ptcl_to_grd[ip], nrows);
//     for (idx_t inode = 0; inode < nodes_per_cell; ++inode) {  
//       N = qgt::shp (xx, yy, inode, c, r, hx, hy, ncols, nrows);
//       dprop[ip] += N * gvar[qgt::gt(inode, c, r, nrows)];
//     }
//   }  
// };


template<typename GT, typename PT>
void
particles_t::g2p
(const std::map<std::string, std::vector<double>>& vars,
 GT const & gvarnames,
 PT const & pvarnames,
 bool apply_mass) {

  if (apply_mass && M.size () != static_cast<std::size_t> (grid.num_global_nodes ()))
    std::cerr << "Mass matrix has wrong size, call build_mass ()" << std::endl;

  using idx_t = particles_t::idx_t;
  const std::size_t nvars = std::size (gvarnames);
  const idx_t nodes_per_cell = grid.nodes_per_cell ();

  // Pointers to the fields to be mapped: the lookup by name in the maps is slow,
  // so it is done here once and not for each particle
  std::vector<std::vector<double> const *> gvar_ptrs (nvars);
  std::vector<std::vector<double> *> dprop_ptrs (nvars);
  for (std::size_t ivar = 0; ivar < nvars; ++ivar) {
    gvar_ptrs[ivar] = &vars.at (getkey (gvarnames, ivar));
    dprop_ptrs[ivar] = &dprops.at (getkey (pvarnames, ivar));
  }

  std::vector<double> N (nodes_per_cell);    // basis functions in the particle position
  std::vector<idx_t> inode_glob (nodes_per_cell);  // global indices of the cell nodes

  for (idx_t ip = 0; ip < this->num_particles; ++ip) {
    const auto & icell = grid[ptcl_to_grd[ip]];
    icell.shp_all (x[ip], y[ip], N);
    icell.gt_all (inode_glob);

    if (apply_mass)
      for (idx_t inode = 0; inode < nodes_per_cell; ++inode)
        N[inode] *= M[inode_glob[inode]];

    for (std::size_t ivar = 0; ivar < nvars; ++ivar) {
      auto const & gvar = *gvar_ptrs[ivar];
      auto & dprop = *dprop_ptrs[ivar];
      for (idx_t inode = 0; inode < nodes_per_cell; ++inode)
        dprop[ip] += N[inode] * gvar[inode_glob[inode]];
    }
  }

  // To use it (once per field) one should add more input fields for BSplines
  // g2p_helper_t helper (x.begin (), y.begin (),
  // 			 gvar.cbegin (), ptcl_to_grd.cbegin (),
  // 			 grid.num_rows (),grid.num_cols(), grid.hx (), grid.hy (),
  // 			 dprop.begin (), grid.nodes_per_cell());

  // range rng (0, this->num_particles);
  // std::for_each (rng.begin (), rng.end (), helper);
}

template<typename str>
void
particles_t::g2pd
(const std::map<std::string, std::vector<double>>& vars,
 std::initializer_list<str> const & gvarnames,
 std::initializer_list<str> const & pxvarnames,
 std::initializer_list<str> const & pyvarnames,
 bool apply_mass) {
  using strlist = std::initializer_list<str> const &;
  g2pd<strlist, strlist> (vars, gvarnames, pxvarnames,
                          pyvarnames, apply_mass);
}

// //! @brief Template class for the implementation
// //! `g2pd` method.
// template<typename GVAR_t, typename PVAR_t, typename P2C_t>
// class
// g2pd_helper_t {

//   using idx_t = particles_t::idx_t;
//   const idx_t nodes_per_cell;
//   const PVAR_t x;
//   const PVAR_t y;
//   const GVAR_t gvar;
//   const P2C_t ptcl_to_grd;
//   const idx_t nrows;
//   const idx_t ncols;
//   const double hx;
//   const double hy;
//   PVAR_t dpropx;
//   PVAR_t dpropy;
  
// public :

//   g2pd_helper_t (const PVAR_t x_, const PVAR_t y_, 
// 		 const GVAR_t gvar_, const P2C_t ptcl_to_grd_, const idx_t nrows_, const idx_t ncols_,
// 		 const double hx_, const double hy_, PVAR_t dpropx_, PVAR_t dpropy_, const idx_t nodes_per_cell_)
//     : x(x_), y(y_),gvar(gvar_),
//       ptcl_to_grd(ptcl_to_grd_), nrows(nrows_), ncols(ncols_), hx(hx_), hy(hy_),
//       dpropx(dpropx_), dpropy(dpropy_), nodes_per_cell(nodes_per_cell_) {};
  
//   void
//   operator() (idx_t ip) {
//     using qgt = quadgrid_t<GVAR_t>;
//     double Nx = 0.0, Ny = 0.0;
//     auto xx = x[ip];
//     auto yy = y[ip];
//     auto r = qgt::gind2row (ptcl_to_grd[ip], nrows);
//     auto c = qgt::gind2col (ptcl_to_grd[ip], nrows);

//     for (idx_t inode = 0; inode < nodes_per_cell; ++inode) {
//       Nx =	qgt::shg (xx, yy, 0, inode, c, r, hx, hy, ncols, nrows);
//       Ny = qgt::shg (xx, yy, 1, inode, c, r, hx, hy, ncols, nrows);
//       dpropx[ip] += Nx * gvar[qgt::gt(inode, c, r, nrows)];
//       dpropy[ip] += Ny * gvar[qgt::gt(inode, c, r, nrows)];

//     }
//   } 
// };
  
template<typename GT, typename PT>
void
particles_t::g2pd
(const std::map<std::string, std::vector<double>>& vars,
 GT const & gvarnames,
 PT const & pxvarnames,
 PT const & pyvarnames,
 bool apply_mass) {

  if (apply_mass && M.size () != static_cast<std::size_t> (grid.num_global_nodes ()))
    std::cerr << "Mass matrix has wrong size, call build_mass ()" << std::endl;

  using idx_t = quadgrid_t<std::vector<double>>::idx_t;
  const std::size_t nvars = std::size (gvarnames);
  const idx_t nodes_per_cell = grid.nodes_per_cell ();

  // Pointers to the fields to be mapped: the lookup by name in the maps is slow,
  // so it is done here once and not for each particle
  std::vector<std::vector<double> const *> gvar_ptrs (nvars);
  std::vector<std::vector<double> *> dpropx_ptrs (nvars), dpropy_ptrs (nvars);
  for (std::size_t ivar = 0; ivar < nvars; ++ivar) {
    gvar_ptrs[ivar] = &vars.at (getkey (gvarnames, ivar));
    dpropx_ptrs[ivar] = &dprops.at (getkey (pxvarnames, ivar));
    dpropy_ptrs[ivar] = &dprops.at (getkey (pyvarnames, ivar));
  }

  std::vector<double> Nx (nodes_per_cell), Ny (nodes_per_cell);  // basis function gradients in the particle position
  std::vector<idx_t> inode_glob (nodes_per_cell);  // global indices of the cell nodes

  for (idx_t ip = 0; ip < this->num_particles; ++ip) {
    const auto & icell = grid[ptcl_to_grd[ip]];
    icell.shg_all (x[ip], y[ip], Nx, Ny);
    icell.gt_all (inode_glob);

    if (apply_mass)
      for (idx_t inode = 0; inode < nodes_per_cell; ++inode) {
        Nx[inode] *= M[inode_glob[inode]];
        Ny[inode] *= M[inode_glob[inode]];
      }

    for (std::size_t ivar = 0; ivar < nvars; ++ivar) {
      auto const & gvar = *gvar_ptrs[ivar];
      auto & dpropx = *dpropx_ptrs[ivar];
      auto & dpropy = *dpropy_ptrs[ivar];
      for (idx_t inode = 0; inode < nodes_per_cell; ++inode) {
        dpropx[ip] += Nx[inode] * gvar[inode_glob[inode]];
        dpropy[ip] += Ny[inode] * gvar[inode_glob[inode]];
      }
    }
  }

  // To use it once per field
  // g2pd_helper_t helper (x.begin (), y.begin (),
  // 			 gvar.cbegin (), ptcl_to_grd.cbegin (),
  // 			 grid.num_rows (), grid.num_cols(), grid.hx (), grid.hy (),
  // 			 dpropx.begin (), dpropy.begin (), grid.nodes_per_cell());

  // range rng (0, this->num_particles);
  // std::for_each (rng.begin (), rng.end (), helper);
}

template<>
void
particles_t::print<particles_t::output_format::octave_ascii>
(std::ostream & os) const;

template<>
void
particles_t::print<particles_t::output_format::json>
(std::ostream & os) const;

template<>
void
particles_t::print<particles_t::output_format::csv>
(std::ostream & os) const;

#endif
