/*
 * Copyright (c) 2013-2015:  G-CSC, Goethe University Frankfurt
 * Author: Christian Wehner
 *
 * This file is part of UG4.
 *
 * UG4 is free software: you can redistribute it and/or modify it under the
 * terms of the GNU Lesser General Public License version 3 (as published by the
 * Free Software Foundation) with the following additional attribution
 * requirements (according to LGPL/GPL v3 §7):
 *
 * (1) The following notice must be displayed in the Appropriate Legal Notices
 * of covered and combined works: "Based on UG4 (www.ug4.org/license)".
 *
 * (2) The following notice must be displayed at a prominent place in the
 * terminal output of covered works: "Based on UG4 (www.ug4.org/license)".
 *
 * (3) The following bibliography is recommended for citation and must be
 * preserved in all covered files:
 * "Reiter, S., Vogel, A., Heppner, I., Rupp, M., and Wittum, G. A massively
 *   parallel geometric multigrid solver on hierarchically distributed grids.
 *   Computing and visualization in science 16, 4 (2013), 151-164"
 * "Vogel, A., Reiter, S., Rupp, M., Nägel, A., and Wittum, G. UG4 -- a novel
 *   flexible software system for simulating pde based models on high performance
 *   computers. Computing and visualization in science 16, 4 (2013), 165-179"
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 * GNU Lesser General Public License for more details.
 */

#ifndef __H__UG__PLUGINS__NAVIER_STOKES__INCOMPRESSIBLE__FV1__SHEAR_STRESS__
#define __H__UG__PLUGINS__NAVIER_STOKES__INCOMPRESSIBLE__FV1__SHEAR_STRESS__

#include "common/common.h"

#include "lib_disc/common/function_group.h"
#include "lib_disc/common/groups_util.h"
#include "lib_disc/local_finite_element/local_finite_element_provider.h"
#include "lib_disc/spatial_disc/user_data/user_data.h"
#include "lib_disc/spatial_disc/user_data/const_user_data.h"
#include "lib_disc/operator/non_linear_operator/newton_solver/newton_update_interface.h"
#include "lib_disc/spatial_disc/disc_util/fv1_geom.h"
#include "lib_grid/tools/subset_group.h"
#include "lib_grid/tools/periodic_boundary_manager.h"
#include "lib_grid/algorithms/attachment_util.h"
#include "../../properties_interface.h"
#include "common/math/ugmath.h"

#include <cmath>
#include <algorithm>
#include <vector>
#include "lib_disc/reference_element/reference_element.h"
#include "lib_disc/reference_element/reference_mapping_provider.h"
#include "lib_disc/spatial_disc/user_data/std_user_data.h"

#include "lib_disc/function_spaces/approximation_space.h"
#include "lib_grid/multi_grid.h"

#ifdef UG_FOR_LUA
#include "bindings/lua/lua_user_data.h"
#endif

#ifdef UG_PARALLEL
#include "lib_grid/parallelization/util/attachment_operations.hpp"
#endif

namespace ug{
namespace NavierStokes{



template<int dim>
void computeElemBarycenter(MathVector<dim>& bary,int NumSh , const MathVector<dim> Vec[]){
	bary = 0;
	for (size_t i=0;i<NumSh;i++){
		bary+=Vec[i];
	}
	bary/=NumSh;
}

////////////////////////////////////////////////////////////////////////////////
// Nodal velocity-gradient reconstruction for SST turbulence
////////////////////////////////////////////////////////////////////////////////

template <typename TGridFunction>
class NodalVelocityGradientFV1
	: public StdUserData<
		  NodalVelocityGradientFV1<TGridFunction>,
		  MathMatrix<TGridFunction::dim, TGridFunction::dim>,
		  TGridFunction::dim>,
	  virtual public INewtonUpdate
{
	typedef typename TGridFunction::domain_type domain_type;
	static const int dim = domain_type::dim;

	typedef typename domain_type::grid_type grid_type;
	typedef typename TGridFunction::template dim_traits<dim>::grid_base_object elem_type;
	typedef typename TGridFunction::template dim_traits<dim>::const_iterator ElemIterator;
	typedef typename TGridFunction::template traits<Vertex>::const_iterator VertexIterator;
	typedef typename domain_type::position_accessor_type position_accessor_type;

	typedef PeriodicAttachmentAccessor<Vertex, ANumber> aVertexNumber;

private:
	SmartPtr<TGridFunction> m_u;
	SmartPtr<ApproximationSpace<domain_type> > m_spApproxSpace;

	grid_type* m_grid;

	// SCV volumes associated with each vertex
	ANumber m_aVol;
	aVertexNumber m_vol;

	// Each tensor component is stored in a scalar attachment.
	// This also permits component-wise MPI reductions.
	ANumber m_aGrad[dim][dim];
	aVertexNumber m_grad[dim][dim];
	
	// Reconstructed gradient of the logarithmic distance.
	ANumber m_aLogGrad[dim];
	aVertexNumber m_logGrad[dim];
	
	// Logarithmic wall-gradient reconstruction.
	SmartPtr<CplUserData<number, dim> > m_spWallDistance;

	bool m_logWallCorrection;
	number m_wallRoughness;
	number m_wallOffset;
	number m_wallMinDistance = 0.0;


public:
	NodalVelocityGradientFV1(
		SmartPtr<ApproximationSpace<domain_type> > approxSpace,
		SmartPtr<TGridFunction> spGridFct)
		: m_u(spGridFct),
		  m_spApproxSpace(approxSpace),
		  m_grid(NULL),
		  m_logWallCorrection(false),
		  m_wallRoughness(0.0),
		  m_wallOffset(0.0)
	{
		for(int d = 0; d < dim; ++d)
		{
			if(m_u->local_finite_element_id(d) !=
			   LFEID(LFEID::LAGRANGE, dim, 1))
			{
				UG_THROW("NodalVelocityGradientFV1: Velocity must use Lagrange P1.");
			}
		}

		domain_type& domain = *m_u->domain().get();
		grid_type& grid = *domain.grid();

		m_grid = &grid;

		grid.template attach_to<Vertex>(m_aVol);
		m_vol.access(grid, m_aVol);

		for(int a = 0; a < dim; ++a)
		{
			for(int b = 0; b < dim; ++b)
			{
				grid.template attach_to<Vertex>(m_aGrad[a][b]);
				m_grad[a][b].access(grid, m_aGrad[a][b]);
			}
			
			grid.template attach_to<Vertex>(m_aLogGrad[a]);
			m_logGrad[a].access(grid, m_aLogGrad[a]);
		}

		// Initialize attachments.
		for(VertexIterator it = m_u->template begin<Vertex>(); it != m_u->template end<Vertex>(); ++it)
		{
			Vertex* vrt = *it;

			m_vol[vrt] = 0.0;

			for(int a = 0; a < dim; ++a)
			{
				for(int b = 0; b < dim; ++b)
					m_grad[a][b][vrt] = 0.0;
				
				m_logGrad[a][vrt] = 0.0;
			}

				
		}
	}

	virtual ~NodalVelocityGradientFV1() {}
	
	void set_log_wall_correction( SmartPtr<CplUserData<number, dim> > spWallDistance, number wallRoughness, number wallOffset, bool enabled)
	{
		if(enabled)
		{
			UG_COND_THROW(
				!spWallDistance.valid(),
				"NodalVelocityGradientFV1: Invalid wall distance.");

			UG_COND_THROW(
				wallRoughness <= 0.0,
				"NodalVelocityGradientFV1: Invalid wall roughness.");

			UG_COND_THROW(
				wallOffset < 0.0,
				"NodalVelocityGradientFV1: Invalid wall offset.");
		}

		m_spWallDistance = spWallDistance;
		m_wallRoughness = wallRoughness;
		m_wallOffset = wallOffset;
		m_logWallCorrection = enabled;
	}
	void set_log_wall_min_distance(number distance)
	{
		UG_COND_THROW(
			!std::isfinite(distance) || distance < 0.0,
			"NodalVelocityGradientFV1: "
			"Invalid minimum wall distance.");

		m_wallMinDistance = distance;
	}
	template <int refDim>
	void evaluate_wall_normal(MathVector<dim> vValue[], GridObject* elem, const MathVector<refDim> vLocIP[],const size_t nip) const
	{
		for(size_t ip = 0; ip < nip; ++ip)
			VecSet(vValue[ip], 0.0);

		if(!m_logWallCorrection || nip == 0)
			return;

		elem_type* element = dynamic_cast<elem_type*>(elem);

		if(element == NULL)
			return;

		const ReferenceObjectID roid = elem->reference_object_id();

		const size_t numVertices = element->num_vertices();

		const LocalShapeFunctionSet<refDim>& trialSpace = LocalFiniteElementProvider::get<refDim>( roid, LFEID(LFEID::LAGRANGE, refDim, 1));

		std::vector<number> shapes;

		for(size_t ip = 0; ip < nip; ++ip)
		{
			trialSpace.shapes(shapes, vLocIP[ip]);

			MathVector<dim> gradLog;
			VecSet(gradLog, 0.0);

			for(size_t sh = 0; sh < numVertices; ++sh)
			{
				Vertex* vrt = element->vertex(sh);

				for(int b = 0; b < dim; ++b)
				{
					gradLog[b] += shapes[sh] * m_logGrad[b][vrt];
				}
			}

			const number gradLogMag = VecTwoNorm(gradLog);

			if(!std::isfinite(gradLogMag) || gradLogMag <= 1.0e-12)
				continue;

			for(int b = 0; b < dim; ++b)
			{
				vValue[ip][b] = gradLog[b] / gradLogMag;
			}
		}
	}
	
	////////////////////////////////////////////////////////////////
	// Interpolate the recovered tensor at FV1 integration points
	////////////////////////////////////////////////////////////////

	template <int refDim>
	void evaluate(
		MathMatrix<dim, dim> vValue[],
		const MathVector<dim> vGlobIP[],
		number time,
		int si,
		GridObject* elem,
		const MathVector<dim> vCornerCoords[],
		const MathVector<refDim> vLocIP[],
		const size_t nip,
		LocalVector* u,
		const MathMatrix<refDim, dim>* vJT = NULL) const
	{
		UG_ASSERT(
			dynamic_cast<elem_type*>(elem) != NULL,
			"NodalVelocityGradientFV1: Unsupported element type.");

		if(nip == 0)
			return;

		elem_type* element = static_cast<elem_type*>(elem);
		const ReferenceObjectID roid = elem->reference_object_id();
		const size_t numVertices = element->num_vertices();
		const LocalShapeFunctionSet<refDim>& trialSpace = LocalFiniteElementProvider::get<refDim>( roid, LFEID(LFEID::LAGRANGE, refDim, 1));

		std::vector<number> shapes;
		std::vector<number> wallDist;

		////////////////////////////////////////////////////////////
		// Evaluate wall distance at the actual integration points.
		////////////////////////////////////////////////////////////

		if(m_logWallCorrection)
		{
			wallDist.resize(nip);

			(*m_spWallDistance)( wallDist.data(), vGlobIP, time, si, elem, vCornerCoords, vLocIP, nip, u, vJT);
		}

		for(size_t ip = 0; ip < nip; ++ip)
		{
			MatSet(vValue[ip], 0.0);

			trialSpace.shapes(shapes, vLocIP[ip]);

			////////////////////////////////////////////////////////
			// Original nodal velocity-gradient interpolation.
			////////////////////////////////////////////////////////

			for(size_t sh = 0; sh < numVertices; ++sh)
			{
				Vertex* vrt = element->vertex(sh);

				for(int a = 0; a < dim; ++a)
				{
					for(int b = 0; b < dim; ++b)
					{
						vValue[ip](a,b) += shapes[sh] * m_grad[a][b][vrt];
					}
				}
			}

			if(!m_logWallCorrection)
				continue;

			////////////////////////////////////////////////////////
			// Interpolate the nodal logarithmic distance gradient.
			////////////////////////////////////////////////////////

			MathVector<dim> gradLog;
			VecSet(gradLog, 0.0);

			for(size_t sh = 0; sh < numVertices; ++sh)
			{
				Vertex* vrt = element->vertex(sh);

				for(int b = 0; b < dim; ++b)
				{
					gradLog[b] += shapes[sh] * m_logGrad[b][vrt];
				}
			}

			////////////////////////////////////////////////////////
			// Local logarithmic gradient correction factor.
			////////////////////////////////////////////////////////

			const number gradLogMag = VecTwoNorm(gradLog);

			const number D = std::max(wallDist[ip], m_wallMinDistance) + m_wallOffset + m_wallRoughness;

			const number denominator = D * gradLogMag;

			// Fallback to the original numerical gradient.
			if(!std::isfinite(denominator) || denominator <= 1.0e-12)
				continue;

			const number correction = 1.0 / denominator;

			////////////////////////////////////////////////////////
			// Local wall-normal direction.
			//
			// n = grad(log(D)) / |grad(log(D))|
			////////////////////////////////////////////////////////

			MathVector<dim> normal;

			for(int b = 0; b < dim; ++b)
				normal[b] = gradLog[b] / gradLogMag;

			////////////////////////////////////////////////////////
			// Wall-normal derivative of the velocity.
			//
			// q = G * n
			////////////////////////////////////////////////////////

			MathVector<dim> q;
			VecSet(q, 0.0);

			for(int a = 0; a < dim; ++a)
			{
				for(int b = 0; b < dim; ++b)
				{
					q[a] += vValue[ip](a,b) * normal[b];
				}
			}

			////////////////////////////////////////////////////////
			// Retain only the tangential component.
			//
			// q = (I - n*n^T) * G * n
			////////////////////////////////////////////////////////

			const number qNormal = VecDot(q, normal);

			for(int a = 0; a < dim; ++a)
				q[a] -= qNormal * normal[a];

			////////////////////////////////////////////////////////
			// Correct the wall-normal tangential velocity gradient.
			//
			// Gcorr = G + (Cw - 1) * q * n^T
			////////////////////////////////////////////////////////

			for(int a = 0; a < dim; ++a)
			{
				for(int b = 0; b < dim; ++b)
				{
					vValue[ip](a,b) += (correction - 1.0) * q[a] * normal[b];
				}
			}
		}
	}

	////////////////////////////////////////////////////////////////
	// Reconstruct the nodal velocity-gradient tensor
	////////////////////////////////////////////////////////////////

	void update()
	{
		UG_LOG("Updating nodal velocity Gradient ... \n");
		domain_type& domain = *m_u->domain().get();

		const position_accessor_type& posAcc =
			domain.position_accessor();

		DimFV1Geometry<dim> geo;

		std::vector<DoFIndex> multInd;

		MathVector<dim>
			coCoord[domain_traits<dim>::MaxNumVerticesOfElem];

		Vertex*
			vVrt[domain_traits<dim>::MaxNumVerticesOfElem];

		// Reset nodal accumulations.
		for(VertexIterator it = m_u->template begin<Vertex>();
			it != m_u->template end<Vertex>(); ++it)
		{
			Vertex* vrt = *it;

			m_vol[vrt] = 0.0;

			for(int a = 0; a < dim; ++a)
			{
				for(int b = 0; b < dim; ++b)
					m_grad[a][b][vrt] = 0.0;
			}

			if(m_logWallCorrection)
			{
				for(int b = 0; b < dim; ++b)
					m_logGrad[b][vrt] = 0.0;
			}
		}

		////////////////////////////////////////////////////////////
		// Accumulate SCV-volume-weighted velocity gradients
		////////////////////////////////////////////////////////////

		for(int si = 0; si < domain.subset_handler()->num_subsets(); ++si)
		{
			ElemIterator iter = m_u->template begin<elem_type>(si);

			ElemIterator iterEnd = m_u->template end<elem_type>(si);

			for(; iter != iterEnd; ++iter)
			{
				elem_type* elem = *iter;

				const size_t numVertices = elem->num_vertices();

				for(size_t i = 0; i < numVertices; ++i)
				{
					vVrt[i] = elem->vertex(i);
					coCoord[i] = posAcc[vVrt[i]];
				}

				geo.update( elem, &coCoord[0], domain.subset_handler().get());
				
				////////////////////////////////////////////////////////////
				// Evaluate logarithmic wall distance at element vertices.
				////////////////////////////////////////////////////////////

				number logDist[domain_traits<dim>::MaxNumVerticesOfElem];

				if(m_logWallCorrection)
				{
					const DimReferenceElement<dim>& refElem = ReferenceElementProvider::get<dim>( elem->reference_object_id());
					MathVector<dim> locCorner[domain_traits<dim>::MaxNumVerticesOfElem];
					number wallDist[domain_traits<dim>::MaxNumVerticesOfElem];

					for(size_t sh = 0; sh < numVertices; ++sh)
						locCorner[sh] = refElem.corner(sh);

					(*m_spWallDistance)( wallDist, coCoord, 0.0, si, elem, coCoord, locCorner, numVertices, NULL, NULL);

					for(size_t sh = 0; sh < numVertices; ++sh)
					{
						const number D = std::max(wallDist[sh], 0.0) + m_wallOffset + m_wallRoughness;

						logDist[sh] = std::log(D / m_wallRoughness);
					}
				}

				// Read element velocity DoFs once.
				number vel[dim][domain_traits<dim>::MaxNumVerticesOfElem];

				for(size_t sh = 0; sh < numVertices; ++sh)
				{
					for(int a = 0; a < dim; ++a)
					{
						multInd.clear();
						m_u->dof_indices(vVrt[sh], a, multInd);

						if(multInd.size() != 1)
							UG_THROW("NodalVelocityGradientFV1: Expected one "
									 "velocity DoF per vertex and component.");

						vel[a][sh] = DoFRef(*m_u, multInd[0]);
					}
				}

				for(size_t i = 0; i < numVertices; ++i)
				{
					const number scvVol = geo.scv(i).volume();

					m_vol[vVrt[i]] += scvVol;

					MathMatrix<dim, dim> gradU;
					MatSet(gradU, 0.0);

					// gradU(a,b) = partial u_a / partial x_b
					for(size_t sh = 0; sh < numVertices; ++sh)
					{
						for(int a = 0; a < dim; ++a)
						{
							for(int b = 0; b < dim; ++b)
							{
								gradU(a,b) += vel[a][sh] * geo.scv(i).global_grad(sh)[b];
							}
						}
					}

					// Accumulate tensor components.
					for(int a = 0; a < dim; ++a)
					{
						for(int b = 0; b < dim; ++b)
						{
							m_grad[a][b][vVrt[i]] += gradU(a,b) * scvVol;
						}
					}
					
					////////////////////////////////////////////////////////////
					// Accumulate SCV-volume-weighted logarithmic gradients.
					////////////////////////////////////////////////////////////

					if(m_logWallCorrection)
					{
						MathVector<dim> gradLog;
						VecSet(gradLog, 0.0);

						for(size_t sh = 0; sh < numVertices; ++sh)
						{
							for(int b = 0; b < dim; ++b)
							{
								gradLog[b] += logDist[sh] * geo.scv(i).global_grad(sh)[b];
							}
						}

						for(int b = 0; b < dim; ++b)
						{
							m_logGrad[b][vVrt[i]] += gradLog[b] * scvVol;
						}
					}
				}
			}
		}

		////////////////////////////////////////////////////////////
		// MPI reduction of nodal accumulations
		////////////////////////////////////////////////////////////

#ifdef UG_PARALLEL

		AttachmentAllReduce<Vertex>( *m_grid, m_aVol, PCL_RO_SUM);

		for(int a = 0; a < dim; ++a)
		{
			for(int b = 0; b < dim; ++b)
			{
				AttachmentAllReduce<Vertex>(*m_grid, m_aGrad[a][b], PCL_RO_SUM);
			}
		}

		if(m_logWallCorrection)
		{
			for(int b = 0; b < dim; ++b)
			{
				AttachmentAllReduce<Vertex>(*m_grid, m_aLogGrad[b], PCL_RO_SUM);
			}
		}

#endif

		////////////////////////////////////////////////////////////
		// Normalize by accumulated vertex-control-volume size
		////////////////////////////////////////////////////////////

		PeriodicBoundaryManager* pbm =
			m_grid->periodic_boundary_manager();

		for(int si = 0; si < domain.subset_handler()->num_subsets(); ++si)
		{
			VertexIterator iter = m_u->template begin<Vertex>(si);
			VertexIterator iterEnd = m_u->template end<Vertex>(si);

			for(; iter != iterEnd; ++iter)
			{
				Vertex* vrt = *iter;

				if(pbm && pbm->is_slave(vrt))
					continue;

				const number volume = m_vol[vrt];

				if(volume <= 0.0)
					continue;

				for(int a = 0; a < dim; ++a)
				{
					for(int b = 0; b < dim; ++b)
					{
						m_grad[a][b][vrt] /= volume;
					}
				}
				if(m_logWallCorrection)
				{
					for(int b = 0; b < dim; ++b)
						m_logGrad[b][vrt] /= volume;
				}
			}
		}
	}


	////////////////////////////////////////////////////////////////
	// UG4 user-data interface
	////////////////////////////////////////////////////////////////

	virtual void operator()( MathMatrix<dim, dim>& value, const MathVector<dim>& globIP, number time, int si) const
	{
		UG_THROW("NodalVelocityGradientFV1: Element required.");
	}

	virtual void operator()(
		MathMatrix<dim, dim> vValue[],
		const MathVector<dim> vGlobIP[],
		number time,
		int si,
		const size_t nip) const
	{
		UG_THROW("NodalVelocityGradientFV1: Element required.");
	}

	virtual void compute( LocalVector* u, GridObject* elem, const MathVector<dim> vCornerCoords[], bool bDeriv = false)
	{
		const int si = this->subset();

		for(size_t s = 0; s < this->num_series(); ++s)
		{
			evaluate<dim>(
				this->values(s),
				this->ips(s),
				this->time(s),
				si,
				elem,
				vCornerCoords,
				this->template local_ips<dim>(s),
				this->num_ip(s),
				u);
		}
	}

	virtual void compute( LocalVectorTimeSeries* u, GridObject* elem, const MathVector<dim> vCornerCoords[], bool bDeriv = false)
	{
		const int si = this->subset();

		for(size_t s = 0; s < this->num_series(); ++s)
		{
			evaluate<dim>(
				this->values(s),
				this->ips(s),
				this->time(s),
				si,
				elem,
				vCornerCoords,
				this->template local_ips<dim>(s),
				this->num_ip(s),
				&(u->solution(this->time_point(s))));
		}
	}

	virtual bool continuous() const
	{
		return true;
	}

	virtual bool requires_grid_fct() const
	{
		return true;
	}
};
////////////////////////////////////////////////////////////////////////////////
// Wall-normal user data from the recovered logarithmic distance gradient
////////////////////////////////////////////////////////////////////////////////

template <typename TGridFunction>
class LogarithmicWallNormalFV1 : public StdUserData<LogarithmicWallNormalFV1<TGridFunction>,MathVector<TGridFunction::dim>,TGridFunction::dim>
{
	static const int dim = TGridFunction::dim;

private:

	SmartPtr<NodalVelocityGradientFV1<TGridFunction> > m_spVelocityGradient;

public:

	LogarithmicWallNormalFV1( SmartPtr<NodalVelocityGradientFV1<TGridFunction> > spVelocityGradient)
		: m_spVelocityGradient(spVelocityGradient)
	{
		UG_COND_THROW( !m_spVelocityGradient.valid(),
			"LogarithmicWallNormalFV1: "
			"Invalid nodal velocity gradient.");
	}

	template <int refDim>
	void evaluate(
		MathVector<dim> vValue[],
		const MathVector<dim> vGlobIP[],
		number time, int si, GridObject* elem,
		const MathVector<dim> vCornerCoords[],
		const MathVector<refDim> vLocIP[],
		const size_t nip, LocalVector* u,
		const MathMatrix<refDim, dim>* vJT = NULL) const
	{
		m_spVelocityGradient-> template evaluate_wall_normal<refDim>(vValue, elem, vLocIP, nip);
	}

	virtual void operator()( MathVector<dim>& value, const MathVector<dim>& globIP, number time, int si) const
	{
		UG_THROW("LogarithmicWallNormalFV1: Element required.");
	}

	virtual void operator()( MathVector<dim> vValue[], const MathVector<dim> vGlobIP[], number time, int si, const size_t nip) const
	{
		UG_THROW("LogarithmicWallNormalFV1: Element required.");
	}

	virtual void compute( LocalVector* u, GridObject* elem, const MathVector<dim> vCornerCoords[], bool bDeriv = false)
	{
		const int si = this->subset();

		for(size_t s = 0; s < this->num_series(); ++s)
		{
			evaluate<dim>( this->values(s), this->ips(s), this->time(s), si, elem, vCornerCoords, this->template local_ips<dim>(s), this->num_ip(s), u);
		}
	}

	virtual void compute( LocalVectorTimeSeries* u, GridObject* elem, const MathVector<dim> vCornerCoords[], bool bDeriv = false)
	{
		const int si = this->subset();

		for(size_t s = 0; s < this->num_series(); ++s)
		{
			evaluate<dim>( this->values(s), this->ips(s), this->time(s), si, elem, vCornerCoords, this->template local_ips<dim>(s), this->num_ip(s), &(u->solution(this->time_point(s))));
		}
	}

	virtual bool continuous() const
	{
		return true;
	}

	virtual bool requires_grid_fct() const
	{
		return true;
	}
};
////////////////////////////////////////////////////////////////////////////////
// Logarithmic wall-function correction for momentum viscosity
////////////////////////////////////////////////////////////////////////////////

template <int dim>
class LogarithmicViscosityCorrectionFV1 : public StdUserData< LogarithmicViscosityCorrectionFV1<dim>, number, dim>
{
private:

	SmartPtr<CplUserData<number, dim> > m_spWallDistance;

	number m_roughness;
	number m_offset;
	number m_minDistance = 0.0;

public:

	LogarithmicViscosityCorrectionFV1(
		SmartPtr<CplUserData<number, dim> > spWallDistance,
		number roughness,
		number offset)
		: m_spWallDistance(spWallDistance),
		  m_roughness(roughness),
		  m_offset(offset)
	{
		UG_COND_THROW(
			!std::isfinite(roughness) || roughness <= 0.0 ||
			!std::isfinite(offset) || offset < 0.0,
			"LogarithmicViscosityCorrectionFV1: "
			"Invalid wall-function parameters.");
	}
	
	void set_log_wall_min_distance(number distance)
	{
		UG_COND_THROW(
			!std::isfinite(distance) || distance < 0.0,
			"LogarithmicViscosityCorrectionFV1: "
			"Invalid minimum wall distance.");

		m_minDistance = distance;
	}

	template <int refDim>
	void evaluate(
		number vValue[],
		const MathVector<dim> vGlobIP[],
		number time,
		int si,
		GridObject* elem,
		const MathVector<dim> vCornerCoords[],
		const MathVector<refDim> vLocIP[],
		const size_t nip,
		LocalVector* u,
		const MathMatrix<refDim, dim>* vJT = NULL) const
	{
		// Default: original viscosity.
		for(size_t ip = 0; ip < nip; ++ip)
			vValue[ip] = 1.0;

		if(nip == 0 || refDim != dim || elem == NULL)
			return;

		const ReferenceObjectID roid = elem->reference_object_id();

		const DimReferenceElement<refDim>& refElem = ReferenceElementProvider::get<refDim>(roid);

		const size_t numSH = refElem.num(0);

		const LocalShapeFunctionSet<refDim>& trialSpace = LocalFiniteElementProvider::get<refDim>( roid, LFEID(LFEID::LAGRANGE, refDim, 1));

		std::vector<number> D(numSH);
		std::vector<number> L(numSH);

		////////////////////////////////////////////////////////
		// Evaluate wall distance at element corners
		////////////////////////////////////////////////////////

		(*m_spWallDistance)( &D[0], vCornerCoords, time, si, elem, vCornerCoords, refElem.corners(), numSH, NULL, NULL);

		for(size_t sh = 0; sh < numSH; ++sh)
		{
			D[sh] = std::max(D[sh], 0.0) + m_offset + m_roughness;

			if(!std::isfinite(D[sh]) || D[sh] <= 0.0)
				return;

			L[sh] = std::log(D[sh] / m_roughness);
		}

		////////////////////////////////////////////////////////
		// Local element geometry
		////////////////////////////////////////////////////////

		DimReferenceMapping<refDim, dim>& mapping =
			ReferenceMappingProvider::get<refDim, dim>(
				roid, vCornerCoords);

		std::vector<number> shapes(numSH);
		std::vector<MathVector<refDim> > localGrad(numSH);

		////////////////////////////////////////////////////////
		// Evaluate correction at integration points
		////////////////////////////////////////////////////////

		for(size_t ip = 0; ip < nip; ++ip)
		{
			trialSpace.shapes( &shapes[0], vLocIP[ip]);

			trialSpace.grads( &localGrad[0], vLocIP[ip]);

			MathMatrix<dim, refDim> JTInv;

			mapping.jacobian_transposed_inverse( JTInv, vLocIP[ip]);

			MathVector<dim> gradD;
			MathVector<dim> gradL;

			VecSet(gradD, 0.0);
			VecSet(gradL, 0.0);

			number H = 0.0;

			for(size_t sh = 0; sh < numSH; ++sh)
			{
				const number DEff = std::max( D[sh], m_minDistance + m_offset + m_roughness);

				H += shapes[sh] / DEff;

				MathVector<dim> globalGrad;

				MatVecMult(globalGrad, JTInv, localGrad[sh]);

				for(int d = 0; d < dim; ++d)
				{
					gradD[d] += (D[sh] - D[0]) * globalGrad[d];

					gradL[d] += (L[sh] - L[0]) * globalGrad[d];
				}
			}

			////////////////////////////////////////////////////
			// Logarithmic viscosity correction
			////////////////////////////////////////////////////

			const number gradD2 = VecDot(gradD, gradD);

			const number numerator = H * gradD2;

			const number denominator = VecDot(gradL, gradD);

			// Recover original viscosity for degenerate
			// or invalid wall-distance gradients.
			if(!std::isfinite(numerator) || !std::isfinite(denominator) || gradD2 <= 1.0e-12 || numerator <= 0.0 || denominator <= 1.0e-12 * numerator)
				continue;

			const number correction = numerator / denominator;

			if(std::isfinite(correction) && correction > 0.0)
			{
				vValue[ip] = correction;
			}
		}
	}

	////////////////////////////////////////////////////////////
	// UG4 user-data interface
	////////////////////////////////////////////////////////////

	virtual void operator()(
		number& value,
		const MathVector<dim>& globIP,
		number time,
		int si) const
	{
		value = 1.0;
	}

	virtual void operator()(
		number vValue[],
		const MathVector<dim> vGlobIP[],
		number time,
		int si,
		const size_t nip) const
	{
		for(size_t ip = 0; ip < nip; ++ip)
			vValue[ip] = 1.0;
	}

	virtual void compute(
		LocalVector* u,
		GridObject* elem,
		const MathVector<dim> vCornerCoords[],
		bool bDeriv = false)
	{
		const int si = this->subset();

		for(size_t s = 0; s < this->num_series(); ++s)
		{
			if(this->dim_local_ips() != dim)
			{
				for(size_t ip = 0; ip < this->num_ip(s); ++ip)
					this->values(s)[ip] = 1.0;

				continue;
			}

			evaluate<dim>(
				this->values(s),
				this->ips(s),
				this->time(s),
				si,
				elem,
				vCornerCoords,
				this->template local_ips<dim>(s),
				this->num_ip(s),
				u);
		}
	}

	virtual void compute(
		LocalVectorTimeSeries* u,
		GridObject* elem,
		const MathVector<dim> vCornerCoords[],
		bool bDeriv = false)
	{
		const int si = this->subset();

		for(size_t s = 0; s < this->num_series(); ++s)
		{
			if(this->dim_local_ips() != dim)
			{
				for(size_t ip = 0; ip < this->num_ip(s); ++ip)
					this->values(s)[ip] = 1.0;

				continue;
			}

			evaluate<dim>(
				this->values(s),
				this->ips(s),
				this->time(s),
				si,
				elem,
				vCornerCoords,
				this->template local_ips<dim>(s),
				this->num_ip(s),
				&(u->solution(this->time_point(s))));
		}
	}

	virtual bool continuous() const
	{
		return false;
	}

	virtual bool requires_grid_fct() const
	{
		return true;
	}
};

/**
concept derived from grid_function_user_data.h
 */
template <typename TGridFunction>
class ShearStressFV1
:     public StdUserData<ShearStressFV1<TGridFunction>, number, TGridFunction::dim>,
      virtual public INewtonUpdate
{
    ///    domain type
    typedef typename TGridFunction::domain_type domain_type;

    ///    algebra type
    typedef typename TGridFunction::algebra_type algebra_type;

    /// position accessor type
    typedef typename domain_type::position_accessor_type position_accessor_type;

    ///    world dimension
    static const int dim = domain_type::dim;

    ///    grid type
    typedef typename domain_type::grid_type grid_type;

    /// element type
    typedef typename TGridFunction::template dim_traits<dim>::grid_base_object elem_type;

    /// MathVector<dim> attachment
    //        typedef MathVector<dim> vecDim;
    //        typedef Attachment<vecDim> AMathVectorDim;

    /// attachment accessor
    typedef PeriodicAttachmentAccessor<Vertex,ANumber > aVertexNumber;

    /// element iterator
    typedef typename TGridFunction::template dim_traits<dim>::const_iterator ElemIterator;

    /// vertex iterator
    typedef typename TGridFunction::template traits<Vertex>::const_iterator VertexIterator;

          private:

    //    ShearRate attachment accessor (interpolated ShearRate in vertices)
    ANumber m_aSR;
    aVertexNumber m_shear_rate;

    //  volume attachment accessor
    ANumber m_aVol;
    aVertexNumber m_vol;

    // level set grid function
    SmartPtr<TGridFunction> m_u;

    //    approximation space for level and surface grid
    SmartPtr<ApproximationSpace<domain_type> > m_spApproxSpace;

    //  grid
    grid_type* m_grid;

          private:

    ///    Data import for source
    SmartPtr<CplUserData<MathVector<dim>,dim> > m_imSource;

          public:
    /////////// Source

    void set_source(SmartPtr<CplUserData<MathVector<dim>, dim> > data)
    {
        m_imSource = data;
    }

    void set_source(number f_x)
    {
        SmartPtr<ConstUserVector<dim> > f(new ConstUserVector<dim>());
        for (int i=0;i<dim;i++){
            f->set_entry(i, f_x);
        }
        set_source(f);
    }

    void set_source(number f_x, number f_y)
    {
        if (dim!=2){
            UG_THROW("NavierStokes: Setting source vector of dimension 2"
                    " to a Discretization for world dim " << dim);
        } else {
            SmartPtr<ConstUserVector<dim> > f(new ConstUserVector<dim>());
            f->set_entry(0, f_x);
            f->set_entry(1, f_y);
            set_source(f);
        }
    }

    void set_source(number f_x, number f_y, number f_z)
    {
        if (dim<3){
            UG_THROW("NavierStokes: Setting source vector of dimension 3"
                    " to a Discretization for world dim " << dim);
        }
        else
        {
            SmartPtr<ConstUserVector<dim> > f(new ConstUserVector<dim>());
            f->set_entry(0, f_x);
            f->set_entry(1, f_y);
            f->set_entry(2, f_z);
            set_source(f);
        }
    }

#ifdef UG_FOR_LUA
    void set_source(const char* fctName)
    {
        set_source(LuaUserDataFactory<MathVector<dim>, dim>::create(fctName));
    }
#endif

          public:
    /// constructor
    ShearStressFV1(SmartPtr<ApproximationSpace<domain_type> > approxSpace,SmartPtr<TGridFunction> spGridFct){
        
		const size_t numFct = spGridFct->num_fct();
		if (numFct != dim+1 && numFct != dim+2 && numFct != dim+4)
			UG_THROW("NavierStokesMultiphase: Need exactly "<<dim+1<<", "<<dim+2<<" or "<<dim+4<<" functions");
		for (int d=0;d<dim+2;d++){
			if (spGridFct->local_finite_element_id(d) != LFEID(LFEID::LAGRANGE, dim, 1)){
				UG_THROW("Component " << d << " in approximation space must be of Lagrange P1 type.");
			}
		}

		m_u = spGridFct;
        domain_type& domain = *m_u->domain().get();
        grid_type& grid = *domain.grid();
        m_grid = &grid;
        m_spApproxSpace = approxSpace;
        set_source(0.0);
        grid.template attach_to<Vertex>(m_aSR);
        grid.template attach_to<Vertex>(m_aVol);
        m_shear_rate.access(grid,m_aSR);
        m_vol.access(grid,m_aVol);
        // set all values to zero
        SetAttachmentValues(m_vol, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
        SetAttachmentValues(m_shear_rate, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
        //this->update();
    }

    virtual ~ShearStressFV1(){};

    template <int refDim>
    inline void evaluate(number vValue[],
                         const MathVector<dim> vGlobIP[],
                         number time, int si,
                         GridObject* elem,
                         const MathVector<dim> vCornerCoords[],
                         const MathVector<refDim> vLocIP[],
                         const size_t nip,
                         LocalVector* u,
                         const MathMatrix<refDim, dim>* vJT = NULL) const
    {
        UG_ASSERT(dynamic_cast<elem_type*>(elem) != NULL, "Unsupported element type");
        elem_type* element = static_cast<elem_type*>(elem);

        //    reference object id
        ReferenceObjectID roid = elem->reference_object_id();

        const size_t numVertices = element->num_vertices();
        //    get domain of grid function
        const domain_type& domain = *m_u->domain().get();

        //    get position accessor
        typedef typename domain_type::position_accessor_type position_accessor_type;
        const position_accessor_type& posAcc = domain.position_accessor();

//        position_accessor_type aaPos = m_u->domain()->position_accessor();

        // coord and vertex array
        MathVector<dim> coCoord[domain_traits<dim>::MaxNumVerticesOfElem];
        Vertex* vVrt[domain_traits<dim>::MaxNumVerticesOfElem];
        DimFV1Geometry<dim> geo;

        for(size_t i = 0; i < numVertices; ++i){
            vVrt[i] = element->vertex(i);
            coCoord[i] = posAcc[vVrt[i]];
        };

        // evaluate finite volume geometry
        geo.update(elem, &(coCoord[0]), domain.subset_handler().get());

		// Lagrange 1 trial space
		const LocalShapeFunctionSet<refDim>& rTrialSpace =
				LocalFiniteElementProvider::get<refDim>(roid, LFEID(LFEID::LAGRANGE, refDim, 1));

        std::vector<number> shapes;
        for (size_t ip=0;ip<nip;ip++)
        {
            number value = 0.0;
			rTrialSpace.shapes(shapes,vLocIP[ip]);
            for (size_t sh=0;sh<numVertices;sh++)
                value += m_shear_rate[vVrt[sh]]*shapes[sh];
            
            vValue[ip] = value;
            
        }
        
        
            
    }; // evaluate

    void update(){
        //    get domain
		UG_LOG("Updating Shear Rate... \n");
        domain_type& domain = *m_u->domain().get();
        //    create Multiindex
        std::vector<DoFIndex> multInd;
        DimFV1Geometry<dim> geo;
        //    coord and vertex array
        MathVector<dim> coCoord[domain_traits<dim>::MaxNumVerticesOfElem];
        MathVector<dim> coGrad[domain_traits<dim>::MaxNumVerticesOfElem];
        Vertex* vVrt[domain_traits<dim>::MaxNumVerticesOfElem];

        //    get position accessor
        typedef typename domain_type::position_accessor_type position_accessor_type;
        const position_accessor_type& posAcc = domain.position_accessor();

        // set volume and p values to zero
        SetAttachmentValues(m_vol, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
        SetAttachmentValues(m_shear_rate, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
        // compute pressure in vertices by averaging
        for(int si = 0; si < domain.subset_handler()->num_subsets(); ++si){
            ElemIterator iter = m_u->template begin<elem_type>(si);
            ElemIterator iterEnd = m_u->template end<elem_type>(si);
            for(  ;iter !=iterEnd; ++iter)
            {
                elem_type* elem = *iter;
                const size_t numVertices = elem->num_vertices();
                for(size_t i = 0; i < numVertices; ++i){
                    vVrt[i] = elem->vertex(i);
                    coCoord[i] = posAcc[vVrt[i]];
                };
                geo.update(elem, &(coCoord[0]), domain.subset_handler().get());
                for(size_t i = 0; i < numVertices; ++i)
				{
                    number scvVol = geo.scv(i).volume();
                    m_vol[vVrt[i]]+=scvVol;
                    
                    MathMatrix<dim,dim> VelGrad; MatSet(VelGrad,0.0);
                    
                    //    sum up contributions of each shape
                    for(size_t sh = 0; sh < numVertices; ++sh)
                    {
                        //  Loop dimensions for derivative
                        for(int d1 = 0; d1 <dim; ++d1)
                        {
                            m_u->dof_indices(elem->vertex(sh), d1, multInd);
                            //    read value of index from vector
                            number uVal = DoFRef(*m_u,multInd[0]);
                        //  Loop dimensions for direction
                            for(int d2 = 0; d2 < dim; ++d2)
                            {
                                VelGrad(d1, d2) += uVal*geo.scv(i).global_grad(sh)[d2];
                            }
                        }
                    }
                    number gamma=0.0;
                    // compute inner sum
                    for(int d1 = 0; d1 < dim; ++d1)
                    {
                        for(int d2 = 0; d2 < dim; ++d2)
                        {
                            gamma += pow((VelGrad(d1,d2) + VelGrad(d2,d1)),2);
                        }
                    }
                    
                    gamma =sqrt((0.5*gamma));
                    
                    
                    m_shear_rate[vVrt[i]] += gamma * scvVol;
                    
                }
            }
        }
		
		#ifdef UG_PARALLEL
			AttachmentAllReduce<Vertex> (*domain.grid(), m_aVol, PCL_RO_SUM);
			AttachmentAllReduce<Vertex> (*domain.grid(), m_aSR, PCL_RO_SUM);
		#endif
		
        PeriodicBoundaryManager* pbm = (domain.grid())->periodic_boundary_manager();
        // go over all vertices and average
        for(int si = 0; si < domain.subset_handler()->num_subsets(); ++si){
            VertexIterator iter = m_u->template begin<Vertex>(si);
            VertexIterator iterEnd = m_u->template end<Vertex>(si);
            for(  ;iter !=iterEnd; ++iter)
            {
                Vertex* vrt = *iter;
                if (pbm && pbm->is_slave(vrt)) continue;
                    m_shear_rate[vrt] /= m_vol[vrt];
            }
        }
    }

          private:
    static const size_t max_number_of_ips = 20;

          public:
    virtual void operator() (number& value,
                             const MathVector<dim>& globIP,
                             number time, int si) const
    {
        UG_THROW("ShearStressUserData: Need element.");
    }

    virtual void operator() (number vValue[],
                             const MathVector<dim> vGlobIP[],
                             number time, int si, const size_t nip) const
    {
        UG_THROW("ShearStress: Need element.");
    }

    virtual void compute(LocalVector* u, GridObject* elem,
                         const MathVector<dim> vCornerCoords[], bool bDeriv = false)
    {
        const int si = this->subset();
        for(size_t s = 0; s < this->num_series(); ++s)
            evaluate<dim>(this->values(s), this->ips(s), this->time(s), si,
                          elem, vCornerCoords, this->template local_ips<dim>(s),
                          this->num_ip(s), u);
    }

    virtual void compute(LocalVectorTimeSeries* u, GridObject* elem,
                         const MathVector<dim> vCornerCoords[], bool bDeriv = false)
    {
        const int si = this->subset();
        for(size_t s = 0; s < this->num_series(); ++s)
            evaluate<dim>(this->values(s), this->ips(s), this->time(s), si,
                          elem, vCornerCoords, this->template local_ips<dim>(s),
                          this->num_ip(s), &(u->solution(this->time_point(s))));
    }

    ///    returns if provided data is continuous over geometric object boundaries
    virtual bool continuous() const {return false;}

    ///    returns if grid function is needed for evaluation
    virtual bool requires_grid_fct() const {return true;}
};

/**
concept derived from grid_function_user_data.h
 */
template <typename TGridFunction>
class ParticlePressureFV1
:     public StdUserData<ParticlePressureFV1<TGridFunction>, number, TGridFunction::dim>,
	  virtual public INewtonUpdate
{
	///    domain type
	typedef typename TGridFunction::domain_type domain_type;

	///    algebra type
	typedef typename TGridFunction::algebra_type algebra_type;

	/// position accessor type
	typedef typename domain_type::position_accessor_type position_accessor_type;

	///    world dimension
	static const int dim = domain_type::dim;
	///    Pressure
	static const int _P_ = domain_type::dim;
	///    Pressure
	static const int _C_ = domain_type::dim+1;

	///    grid type
	typedef typename domain_type::grid_type grid_type;

	/// element type
	typedef typename TGridFunction::template dim_traits<dim>::grid_base_object elem_type;

	/// MathVector<dim> attachment
	//        typedef MathVector<dim> vecDim;
	//        typedef Attachment<vecDim> AMathVectorDim;

	/// attachment accessor
	typedef PeriodicAttachmentAccessor<Vertex,ANumber > aVertexNumber;

	/// element iterator
	typedef typename TGridFunction::template dim_traits<dim>::const_iterator ElemIterator;

	/// vertex iterator
	typedef typename TGridFunction::template traits<Vertex>::const_iterator VertexIterator;

		  private:

	//    ShearRate attachment accessor (interpolated ShearRate in vertices)
	ANumber m_aSR;
	aVertexNumber m_shear_rate;

	//  volume attachment accessor
	ANumber m_aVol;
	aVertexNumber m_vol;

	// level set grid function
	SmartPtr<TGridFunction> m_u;

	//    approximation space for level and surface grid
	SmartPtr<ApproximationSpace<domain_type> > m_spApproxSpace;

	//  grid
	grid_type* m_grid;

		  private:

	///    Data import for source
	SmartPtr<CplUserData<MathVector<dim>,dim> > m_imSource;
	Interface<dim>* Inter;

		  public:
	/////////// Source

	void set_source(SmartPtr<CplUserData<MathVector<dim>, dim> > data)
	{
		m_imSource = data;
	}

	void set_source(number f_x)
	{
		SmartPtr<ConstUserVector<dim> > f(new ConstUserVector<dim>());
		for (int i=0;i<dim;i++){
			f->set_entry(i, f_x);
		}
		set_source(f);
	}

	void set_source(number f_x, number f_y)
	{
		if (dim!=2){
			UG_THROW("NavierStokes: Setting source vector of dimension 2"
					" to a Discretization for world dim " << dim);
		} else {
			SmartPtr<ConstUserVector<dim> > f(new ConstUserVector<dim>());
			f->set_entry(0, f_x);
			f->set_entry(1, f_y);
			set_source(f);
		}
	}

	void set_source(number f_x, number f_y, number f_z)
	{
		if (dim<3){
			UG_THROW("NavierStokes: Setting source vector of dimension 3"
					" to a Discretization for world dim " << dim);
		}
		else
		{
			SmartPtr<ConstUserVector<dim> > f(new ConstUserVector<dim>());
			f->set_entry(0, f_x);
			f->set_entry(1, f_y);
			f->set_entry(2, f_z);
			set_source(f);
		}
	}

#ifdef UG_FOR_LUA
	void set_source(const char* fctName)
	{
		set_source(LuaUserDataFactory<MathVector<dim>, dim>::create(fctName));
	}
#endif
	  void set_phase_parameters(Interface<dim>* user)
	  {
		  if (!user) UG_THROW("Interface pointer is null!");
		  if (!user->valid())
			  UG_THROW("Interface parameters has not been initialized");
		  Inter = user;
	  }

		  public:
	/// constructor
	ParticlePressureFV1(SmartPtr<ApproximationSpace<domain_type> > approxSpace,SmartPtr<TGridFunction> spGridFct){
		
		const size_t numFct = spGridFct->num_fct();
		if (numFct != dim+1 && numFct != dim+2 && numFct != dim+4)
			UG_THROW("NavierStokesMultiphase: Need exactly "<<dim+1<<", "<<dim+2<<" or "<<dim+4<<" functions");
		for (int d=0;d<dim+2;d++)
		{
			if (spGridFct->local_finite_element_id(d) != LFEID(LFEID::LAGRANGE, dim, 1)){
				UG_THROW("Component " << d << " in approximation space must be of Lagrange P1 type.");
			}
		}
		m_u = spGridFct;
		domain_type& domain = *m_u->domain().get();
		grid_type& grid = *domain.grid();
		m_grid = &grid;
		m_spApproxSpace = approxSpace;
		set_source(0.0);
		grid.template attach_to<Vertex>(m_aSR);
		grid.template attach_to<Vertex>(m_aVol);
		m_shear_rate.access(grid,m_aSR);
		m_vol.access(grid,m_aVol);
		// set all values to zero
		SetAttachmentValues(m_vol, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		SetAttachmentValues(m_shear_rate, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		//this->update();
	}

	virtual ~ParticlePressureFV1(){};

	template <int refDim>
	inline void evaluate(number vValue[],
						 const MathVector<dim> vGlobIP[],
						 number time, int si,
						 GridObject* elem,
						 const MathVector<dim> vCornerCoords[],
						 const MathVector<refDim> vLocIP[],
						 const size_t nip,
						 LocalVector* u,
						 const MathMatrix<refDim, dim>* vJT = NULL) const
	{
		UG_ASSERT(dynamic_cast<elem_type*>(elem) != NULL, "Unsupported element type");
		elem_type* element = static_cast<elem_type*>(elem);

		//    reference object id
		ReferenceObjectID roid = elem->reference_object_id();

		const size_t numVertices = element->num_vertices();
		const size_t MaxVertices = domain_traits<dim>::MaxNumVerticesOfElem;
		//    get domain of grid function
		const domain_type& domain = *m_u->domain().get();

		//    get position accessor
		typedef typename domain_type::position_accessor_type position_accessor_type;
		const position_accessor_type& posAcc = domain.position_accessor();

//        position_accessor_type aaPos = m_u->domain()->position_accessor();

		// coord and vertex array
		MathVector<dim> coCoord[domain_traits<dim>::MaxNumVerticesOfElem];
		Vertex* vVrt[domain_traits<dim>::MaxNumVerticesOfElem];
		DimFV1Geometry<dim> geo;

		for(size_t i = 0; i < numVertices; ++i){
			vVrt[i] = element->vertex(i);
			coCoord[i] = posAcc[vVrt[i]];
		};

		// evaluate finite volume geometry
		geo.update(elem, &(coCoord[0]), domain.subset_handler().get());

		// Lagrange 1 trial space
		const LocalShapeFunctionSet<refDim>& rTrialSpace =
				LocalFiniteElementProvider::get<refDim>(roid, LFEID(LFEID::LAGRANGE, refDim, 1));

		std::vector<number> shapes;
		number Ps[numVertices];
		number Gamma[numVertices];
		for (size_t sh=0;sh<numVertices;sh++)
			Gamma[sh] = m_shear_rate[vVrt[sh]];
		
		//Inter->Ps( Ps, NULL, Gamma, *u, _C_, numVertices, false);
		
		for (size_t ip=0;ip<nip;ip++)
		{
			number value = 0.0;

			rTrialSpace.shapes(shapes,vLocIP[ip]);
			
			
			for (size_t sh=0;sh<numVertices;sh++)
				value += Gamma[sh]*shapes[sh];
			
			vValue[ip] = value;
			
		}
		
		
			
	}; // evaluate

	void update(){
		//    get domain
		UG_LOG("Updating Particle Pressure Ps... \n");
		
		domain_type& domain = *m_u->domain().get();
		//    create Multiindex
		std::vector<DoFIndex> multInd;
		DimFV1Geometry<dim> geo;
		//    coord and vertex array
		MathVector<dim> coCoord[domain_traits<dim>::MaxNumVerticesOfElem];
		MathVector<dim> coGrad[domain_traits<dim>::MaxNumVerticesOfElem];
		Vertex* vVrt[domain_traits<dim>::MaxNumVerticesOfElem];

		//    get position accessor
		typedef typename domain_type::position_accessor_type position_accessor_type;
		const position_accessor_type& posAcc = domain.position_accessor();

		// set volume and p values to zero
		SetAttachmentValues(m_vol, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		SetAttachmentValues(m_shear_rate, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		// compute pressure in vertices by averaging
		for(int si = 0; si < domain.subset_handler()->num_subsets(); ++si){
			ElemIterator iter = m_u->template begin<elem_type>(si);
			ElemIterator iterEnd = m_u->template end<elem_type>(si);
			for(  ;iter !=iterEnd; ++iter)
			{
				elem_type* elem = *iter;
				const size_t numVertices = elem->num_vertices();
				for(size_t i = 0; i < numVertices; ++i){
					vVrt[i] = elem->vertex(i);
					coCoord[i] = posAcc[vVrt[i]];
				};
				geo.update(elem, &(coCoord[0]), domain.subset_handler().get());
				for(size_t i = 0; i < numVertices; ++i){
					number scvVol = geo.scv(i).volume();
					m_vol[vVrt[i]]+=scvVol;
					
					MathMatrix<dim,dim> VelGrad; MatSet(VelGrad,0.0);
					
					//    sum up contributions of each shape
					for(size_t sh = 0; sh < numVertices; ++sh)
					{
						//  Loop dimensions for derivative
						for(int d1 = 0; d1 <dim; ++d1)
						{
							m_u->dof_indices(elem->vertex(sh), d1, multInd);
							//    read value of index from vector
							number uVal = DoFRef(*m_u,multInd[0]);
						//  Loop dimensions for direction
							for(int d2 = 0; d2 < dim; ++d2)
							{
								VelGrad(d1, d2) += uVal*geo.scv(i).global_grad(sh)[d2];
							}
						}
					}
					number gamma=0.0;
					// compute inner sum
					for(int d1 = 0; d1 < dim; ++d1)
					{
						for(int d2 = 0; d2 < dim; ++d2)
						{
							gamma += pow((VelGrad(d1,d2) + VelGrad(d2,d1)),2);
						}
					}
					
					gamma =sqrt((0.5*gamma));
					
					
					m_shear_rate[vVrt[i]] += gamma * scvVol;
					
				}
			}
		}
		PeriodicBoundaryManager* pbm = (domain.grid())->periodic_boundary_manager();
		// go over all vertices and average
		for(int si = 0; si < domain.subset_handler()->num_subsets(); ++si){
			VertexIterator iter = m_u->template begin<Vertex>(si);
			VertexIterator iterEnd = m_u->template end<Vertex>(si);
			for(  ;iter !=iterEnd; ++iter)
			{
				Vertex* vrt = *iter;
				if (pbm && pbm->is_slave(vrt)) continue;
					m_shear_rate[vrt] /= m_vol[vrt];
			}
		}
	}

		  private:
	static const size_t max_number_of_ips = 20;

		  public:
	virtual void operator() (number& value,
							 const MathVector<dim>& globIP,
							 number time, int si) const
	{
		UG_THROW("LevelSetUserData: Need element.");
	}

	virtual void operator() (number vValue[],
							 const MathVector<dim> vGlobIP[],
							 number time, int si, const size_t nip) const
	{
		UG_THROW("LevelSetUserData: Need element.");
	}

	virtual void compute(LocalVector* u, GridObject* elem,
						 const MathVector<dim> vCornerCoords[], bool bDeriv = false)
	{
		const int si = this->subset();
		for(size_t s = 0; s < this->num_series(); ++s)
			evaluate<dim>(this->values(s), this->ips(s), this->time(s), si,
						  elem, vCornerCoords, this->template local_ips<dim>(s),
						  this->num_ip(s), u);
	}

	virtual void compute(LocalVectorTimeSeries* u, GridObject* elem,
						 const MathVector<dim> vCornerCoords[], bool bDeriv = false)
	{
		const int si = this->subset();
		for(size_t s = 0; s < this->num_series(); ++s)
			evaluate<dim>(this->values(s), this->ips(s), this->time(s), si,
						  elem, vCornerCoords, this->template local_ips<dim>(s),
						  this->num_ip(s), &(u->solution(this->time_point(s))));
	}

	///    returns if provided data is continuous over geometric object boundaries
	virtual bool continuous() const {return false;}

	///    returns if grid function is needed for evaluation
	virtual bool requires_grid_fct() const {return true;}
};


/**
concept derived from grid_function_user_data.h
 */
template <typename TGridFunction>
class PressureGradientMean
:     public StdUserData<PressureGradientMean<TGridFunction>, MathVector<TGridFunction::dim>, TGridFunction::dim>,
	  virtual public INewtonUpdate
{
	///    domain type
	typedef typename TGridFunction::domain_type domain_type;

	///    algebra type
	typedef typename TGridFunction::algebra_type algebra_type;

	/// position accessor type
	typedef typename domain_type::position_accessor_type position_accessor_type;

	///    world dimension
	static const int dim = domain_type::dim;
	///    Pressure
	static const int _P_ = domain_type::dim;
	///    Pressure
	static const int _C_ = domain_type::dim+1;

	///    grid type
	typedef typename domain_type::grid_type grid_type;

	/// element type
	typedef typename TGridFunction::template dim_traits<dim>::grid_base_object elem_type;

	/// MathVector<dim> attachment
	typedef MathVector<dim> vecDim;
	typedef Attachment<vecDim> AMathVectorDim;

	/// attachment accessor
	typedef PeriodicAttachmentAccessor<Vertex,ANumber > aVertexNumber;
	typedef PeriodicAttachmentAccessor<Vertex,AMathVectorDim > aVertexDimVector;

	/// element iterator
	typedef typename TGridFunction::template dim_traits<dim>::const_iterator ElemIterator;

	/// vertex iterator
	typedef typename TGridFunction::template traits<Vertex>::const_iterator VertexIterator;

private:

	//    Normal attachment accessor (average normal in vertices)
	AMathVectorDim m_aGradient;
	aVertexDimVector m_gradient;
	
	//    Normal attachment accessor (average normal in vertices)
	//AMathVectorDim m_aTang;
	//aVertexDimVector m_tang;

	//  volume attachment accessor
	ANumber m_aVol;
	aVertexNumber m_vol;

	// level set grid function
	SmartPtr<TGridFunction> m_u;

	//    approximation space for level and surface grid
	SmartPtr<ApproximationSpace<domain_type> > m_spApproxSpace;

	//  grid
	grid_type* m_grid;
	
	number m_limit = 1e-03;
	number m_limit_grad = 1e-03;
	number m_theta_cr = 34.0*3.1416/180.0;

private:

	///    Data import for source
	SmartPtr<CplUserData<MathVector<dim>,dim> > m_imSource;
	Interface<dim>* Inter;

		  public:
	void set_theta(number data)
	{
		m_theta_cr = data*3.1416/180.0;
	}
	void set_gradient_limit(number data)
	{
		m_limit = data;
		m_limit_grad = 0.001 * data;
	}
	
	void set_phase_parameters(Interface<dim>* user)
	{
		if (!user) UG_THROW("Interface pointer is null!");
		if (!user->valid())
			UG_THROW("Interface parameters has not been initialized");
		Inter = user;
	}

public:
	/// constructor
	PressureGradientMean(SmartPtr<ApproximationSpace<domain_type> > approxSpace,SmartPtr<TGridFunction> spGridFct){
		
		const size_t numFct = spGridFct->num_fct();
		if (numFct != dim+1 && numFct != dim+2 && numFct != dim+4)
			UG_THROW("NavierStokesMultiphase: Need exactly "<<dim+1<<", "<<dim+2<<" or "<<dim+4<<" functions");
		for (int d=0;d<dim+2;d++)
		{
			if (spGridFct->local_finite_element_id(d) != LFEID(LFEID::LAGRANGE, dim, 1)){
				UG_THROW("Component " << d << " in approximation space must be of Lagrange P1 type.");
			}
		}
		m_u = spGridFct;
		domain_type& domain = *m_u->domain().get();
		grid_type& grid = *domain.grid();
		m_grid = &grid;
		m_spApproxSpace = approxSpace;
		grid.template attach_to<Vertex>(m_aGradient);
		//grid.template attach_to<Vertex>(m_aTang);
		grid.template attach_to<Vertex>(m_aVol);
		m_gradient.access(grid,m_aGradient);
		//m_tang.access(grid,m_aTang);
		m_vol.access(grid,m_aVol);
		// set all values to zero
		SetAttachmentValues(m_vol, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		SetAttachmentValues(m_gradient, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		//SetAttachmentValues(m_tang, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		//this->update();
	}

	virtual ~PressureGradientMean(){};

	template <int refDim>
	inline void evaluate(MathVector<dim> vValue[],
						 const MathVector<dim> vGlobIP[],
						 number time, int si,
						 GridObject* elem,
						 const MathVector<dim> vCornerCoords[],
						 const MathVector<refDim> vLocIP[],
						 const size_t nip,
						 LocalVector* u,
						 const MathMatrix<refDim, dim>* vJT = NULL) const
	{
		UG_ASSERT(dynamic_cast<elem_type*>(elem) != NULL, "Unsupported element type");
		elem_type* element = static_cast<elem_type*>(elem);

		//    reference object id
		ReferenceObjectID roid = elem->reference_object_id();

		const size_t numVertices = element->num_vertices();
		const size_t MaxVertices = domain_traits<dim>::MaxNumVerticesOfElem;
		//    get domain of grid function
		const domain_type& domain = *m_u->domain().get();

		//    get position accessor
		typedef typename domain_type::position_accessor_type position_accessor_type;
		const position_accessor_type& posAcc = domain.position_accessor();

//        position_accessor_type aaPos = m_u->domain()->position_accessor();

		// coord and vertex array
		MathVector<dim> coCoord[numVertices];
		Vertex* vVrt[numVertices];
		DimFV1Geometry<dim> geo;

		for(size_t i = 0; i < numVertices; ++i){
			vVrt[i] = element->vertex(i);
			coCoord[i] = posAcc[vVrt[i]];
		};

		// evaluate finite volume geometry
		geo.update(elem, &(coCoord[0]), domain.subset_handler().get());

		// Lagrange 1 trial space
		const LocalShapeFunctionSet<refDim>& rTrialSpace =
				LocalFiniteElementProvider::get<refDim>(roid, LFEID(LFEID::LAGRANGE, refDim, 1));

		std::vector<number> shapes;
		

	//    storage for shape function at ip
		MathVector<refDim> vLocGrad[numVertices];
		MathVector<refDim> locGrad;

	//    Reference Mapping
		MathMatrix<dim, refDim> JTInv;
		
		DimReferenceMapping<refDim, dim>& mapping = ReferenceMappingProvider::get<refDim, dim>(roid, coCoord);
		
		
		for (size_t ip=0;ip<nip;ip++)
		{
			MathVector<dim> gradientP = 0.0;
			
			//MathVector<dim> GradC = 0.0;
			rTrialSpace.shapes(shapes,vLocIP[ip]);
			
			
			for (size_t sh=0;sh<numVertices;sh++)
				for(int d = 0; d < refDim; ++d)
				{
					gradientP[d] += m_gradient[vVrt[sh]][d]*shapes[sh];
				}
			
			vValue[ip] = gradientP;
		}
		
		
			
	}; // evaluate

	void update(){
		//    get domain
		UG_LOG("Updating PressureGradientMean... \n");
		domain_type& domain = *m_u->domain().get();
		//    create Multiindex
		std::vector<DoFIndex> multInd;
		DimFV1Geometry<dim> geo;
		//    coord and vertex array
		MathVector<dim> coCoord[domain_traits<dim>::MaxNumVerticesOfElem];
		MathVector<dim> coGrad[domain_traits<dim>::MaxNumVerticesOfElem];
		Vertex* vVrt[domain_traits<dim>::MaxNumVerticesOfElem];

		//    get position accessor
		typedef typename domain_type::position_accessor_type position_accessor_type;
		const position_accessor_type& posAcc = domain.position_accessor();

		// set volume, tang and normal values to zero
		SetAttachmentValues(m_vol, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		SetAttachmentValues(m_gradient, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		//SetAttachmentValues(m_tang, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		// compute pressure in vertices by averaging
		for(int si = 0; si < domain.subset_handler()->num_subsets(); ++si){
			ElemIterator iter = m_u->template begin<elem_type>(si);
			ElemIterator iterEnd = m_u->template end<elem_type>(si);
			for(  ;iter !=iterEnd; ++iter)
			{
				elem_type* elem = *iter;
				const size_t numVertices = elem->num_vertices();
				for(size_t i = 0; i < numVertices; ++i){
					vVrt[i] = elem->vertex(i);
					coCoord[i] = posAcc[vVrt[i]];
				};
				geo.update(elem, &(coCoord[0]), domain.subset_handler().get());
				for(size_t i = 0; i < numVertices; ++i){
					number scvVol = geo.scv(i).volume();
					
					MathVector<dim> GradP; VecSet(GradP,0.0);
					
					//    sum up contributions of each shape
					for(size_t sh = 0; sh < numVertices; ++sh)
					{
						m_u->dof_indices(elem->vertex(sh), _P_, multInd);
						//    read value of index from vector
						number uVal = DoFRef(*m_u,multInd[0]);
						//uVal = fmax(uVal, 0.0);
						//  Loop dimensions for derivative
						for(int d1 = 0; d1 <dim; ++d1)
						{
							GradP[d1] += uVal*geo.scv(i).global_grad(sh)[d1];
						}
					}

					m_vol[vVrt[i]]+=scvVol;
					for(int d1 = 0; d1 <dim; ++d1)
						m_gradient[vVrt[i]][d1] += GradP[d1] * scvVol;
					
					
				}
			}
		}
		
		#ifdef UG_PARALLEL
			AttachmentAllReduce<Vertex> (*domain.grid(), m_aVol, PCL_RO_SUM);
			AttachmentAllReduce<Vertex> (*domain.grid(), m_aGradient, PCL_RO_SUM);
		#endif
		
		PeriodicBoundaryManager* pbm = (domain.grid())->periodic_boundary_manager();
		// go over all vertices and average
		for(int si = 0; si < domain.subset_handler()->num_subsets(); ++si){
			VertexIterator iter = m_u->template begin<Vertex>(si);
			VertexIterator iterEnd = m_u->template end<Vertex>(si);
			for(  ;iter !=iterEnd; ++iter)
			{
				Vertex* vrt = *iter;
				if (pbm && pbm->is_slave(vrt)) continue;

				for(int d1 = 0; d1 <dim; ++d1)
					m_gradient[vrt][d1] /= m_vol[vrt];

				/*MathVector<dim> tang; VecSet(tang,0.0);
				if(dim == 2)
				{
					number ss;
					if(fabs(m_normal[vrt][0])<m_limit)
						ss = 1.0;
					else
						ss = (m_normal[vrt][0]*m_normal[vrt][1]>0.0)? 1.0 : -1.0;
					
					tang[0] =   ss * m_normal[vrt][1];
					tang[1] = - fabs(m_normal[vrt][0]);
				}
				else if (dim == 3)
				{
					tang[0] = -m_normal[vrt][0]*m_normal[vrt][1];
					tang[1] = -m_normal[vrt][1]*m_normal[vrt][2];
					tang[2] =  m_normal[vrt][0]*m_normal[vrt][0] + m_normal[vrt][1]*m_normal[vrt][1];
					UG_THROW("MeanPressureGradient: Works only for Dim = 2");
				}
				else UG_THROW("MeanPressureGradient: Works only for Dim = 2 , 3");

				//VecScale(tang, tang,1.0/VecTwoNorm(tang));
				m_tang[vrt] = tang;*/
				
			}
		}
	}

private:
	static const size_t max_number_of_ips = 20;

public:
	virtual void operator() (MathVector<dim>& value,
							 const MathVector<dim>& globIP,
							 number time, int si) const
	{
		UG_THROW("PressureGradientMean: Need element.");
	}

	virtual void operator() (MathVector<dim> vValue[],
							 const MathVector<dim> vGlobIP[],
							 number time, int si, const size_t nip) const
	{
		UG_THROW("PressureGradientMean: Need element.");
	}

	virtual void compute(LocalVector* u, GridObject* elem,
						 const MathVector<dim> vCornerCoords[], bool bDeriv = false)
	{
		const int si = this->subset();
		for(size_t s = 0; s < this->num_series(); ++s)
			evaluate<dim>(this->values(s), this->ips(s), this->time(s), si,
						  elem, vCornerCoords, this->template local_ips<dim>(s),
						  this->num_ip(s), u);
	}

	virtual void compute(LocalVectorTimeSeries* u, GridObject* elem,
						 const MathVector<dim> vCornerCoords[], bool bDeriv = false)
	{
		const int si = this->subset();
		for(size_t s = 0; s < this->num_series(); ++s)
			evaluate<dim>(this->values(s), this->ips(s), this->time(s), si,
						  elem, vCornerCoords, this->template local_ips<dim>(s),
						  this->num_ip(s), &(u->solution(this->time_point(s))));
	}

	///    returns if provided data is continuous over geometric object boundaries
	virtual bool continuous() const {return false;}

	///    returns if grid function is needed for evaluation
	virtual bool requires_grid_fct() const {return true;}
};

/**
concept derived from grid_function_user_data.h
 */
template <typename TGridFunction>
class DuneNormal
:     public StdUserData<DuneNormal<TGridFunction>, MathVector<TGridFunction::dim>, TGridFunction::dim>,
	  virtual public INewtonUpdate
{
	///    domain type
	typedef typename TGridFunction::domain_type domain_type;

	///    algebra type
	typedef typename TGridFunction::algebra_type algebra_type;

	/// position accessor type
	typedef typename domain_type::position_accessor_type position_accessor_type;

	///    world dimension
	static const int dim = domain_type::dim;
	///    Pressure
	static const int _P_ = domain_type::dim;
	///    Pressure
	static const int _C_ = domain_type::dim+1;

	///    grid type
	typedef typename domain_type::grid_type grid_type;

	/// element type
	typedef typename TGridFunction::template dim_traits<dim>::grid_base_object elem_type;

	/// MathVector<dim> attachment
	typedef MathVector<dim> vecDim;
	typedef Attachment<vecDim> AMathVectorDim;

	/// attachment accessor
	typedef PeriodicAttachmentAccessor<Vertex,ANumber > aVertexNumber;
	typedef PeriodicAttachmentAccessor<Vertex,AMathVectorDim > aVertexDimVector;

	/// element iterator
	typedef typename TGridFunction::template dim_traits<dim>::const_iterator ElemIterator;

	/// vertex iterator
	typedef typename TGridFunction::template traits<Vertex>::const_iterator VertexIterator;

private:

	//    Normal attachment accessor (average normal in vertices)
	AMathVectorDim m_aNewNormal;
	aVertexDimVector m_new_normal;
	
	//    Normal attachment accessor (average normal in vertices)
	AMathVectorDim m_aOldNormal;
	aVertexDimVector m_old_normal;
	
	//    Normal attachment accessor (average normal in vertices)
	//AMathVectorDim m_aTang;
	//aVertexDimVector m_tang;

	//  volume attachment accessor
	ANumber m_aVol;
	aVertexNumber m_vol;

	// level set grid function
	SmartPtr<TGridFunction> m_u;

	//    approximation space for level and surface grid
	SmartPtr<ApproximationSpace<domain_type> > m_spApproxSpace;

	//  grid
	grid_type* m_grid;
	
	number m_grad = 2.0;
	number m_theta_cr = 34.0*3.1416/180.0;
	number m_omega = 1.0;

private:

	///    Data import for source
	SmartPtr<CplUserData<MathVector<dim>,dim> > m_imSource;
	Interface<dim>* Inter;

public:
	
	void set_omega(number data)
	{
		if (data>1.0 || data<0.0)
			UG_THROW("Normal: Damping factor must be between 1.0 and 0.0");
		m_omega = data;
	}
	
	void set_theta(number data)
	{
		m_theta_cr = data*3.1416/180.0;
	}
	void set_gradient_limit(number data)
	{
		m_grad = data;
	}
	
	void set_phase_parameters(Interface<dim>* user)
	{
		if (!user) UG_THROW("Interface pointer is null!");
		if (!user->valid())
			UG_THROW("Interface parameters has not been initialized");
		Inter = user;
	}

public:
	/// constructor
	DuneNormal(SmartPtr<ApproximationSpace<domain_type> > approxSpace,SmartPtr<TGridFunction> spGridFct){
		
		const size_t numFct = spGridFct->num_fct();
		if (numFct != dim+1 && numFct != dim+2 && numFct != dim+4)
			UG_THROW("NavierStokesMultiphase: Need exactly "<<dim+1<<", "<<dim+2<<" or "<<dim+4<<" functions");
		for (int d=0;d<dim+2;d++)
		{
			if (spGridFct->local_finite_element_id(d) != LFEID(LFEID::LAGRANGE, dim, 1)){
				UG_THROW("Component " << d << " in approximation space must be of Lagrange P1 type.");
			}
		}
		m_u = spGridFct;
		domain_type& domain = *m_u->domain().get();
		grid_type& grid = *domain.grid();
		m_grid = &grid;
		m_spApproxSpace = approxSpace;
		grid.template attach_to<Vertex>(m_aNewNormal);
		grid.template attach_to<Vertex>(m_aOldNormal);
		grid.template attach_to<Vertex>(m_aVol);
		m_new_normal.access(grid,m_aNewNormal);
		m_old_normal.access(grid,m_aOldNormal);
		m_vol.access(grid,m_aVol);
		// set all values to zero
		SetAttachmentValues(m_vol, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		SetAttachmentValues(m_new_normal, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		SetAttachmentValues(m_old_normal, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		
		
		//this->update();
	}

	virtual ~DuneNormal(){};

	template <int refDim>
	inline void evaluate(MathVector<dim> vValue[],
						 const MathVector<dim> vGlobIP[],
						 number time, int si,
						 GridObject* elem,
						 const MathVector<dim> vCornerCoords[],
						 const MathVector<refDim> vLocIP[],
						 const size_t nip,
						 LocalVector* u,
						 const MathMatrix<refDim, dim>* vJT = NULL) const
	{
		UG_ASSERT(dynamic_cast<elem_type*>(elem) != NULL, "Unsupported element type");
		elem_type* element = static_cast<elem_type*>(elem);

		//    reference object id
		ReferenceObjectID roid = elem->reference_object_id();

		const size_t numVertices = element->num_vertices();

		//    get domain of grid function
		const domain_type& domain = *m_u->domain().get();

		//    get position accessor
		typedef typename domain_type::position_accessor_type position_accessor_type;
		const position_accessor_type& posAcc = domain.position_accessor();

//        position_accessor_type aaPos = m_u->domain()->position_accessor();

		// coord and vertex array
		MathVector<dim> coCoord[numVertices];
		Vertex* vVrt[numVertices];
		DimFV1Geometry<dim> geo;

		for(size_t i = 0; i < numVertices; ++i){
			vVrt[i] = element->vertex(i);
			coCoord[i] = posAcc[vVrt[i]];
		};

		// evaluate finite volume geometry
		geo.update(elem, &(coCoord[0]), domain.subset_handler().get());

		// Lagrange 1 trial space
		const LocalShapeFunctionSet<refDim>& rTrialSpace =
				LocalFiniteElementProvider::get<refDim>(roid, LFEID(LFEID::LAGRANGE, refDim, 1));

		std::vector<number> shapes;
		
		MathVector<refDim> LocIP = 0.0;
		
		
		for(size_t sh = 0; sh < numVertices; ++sh)
		{
			//     get current SCV
			const typename DimFV1Geometry<dim>::SCV& scv = geo.scv(sh);
		
			for(int d = 0; d < refDim; ++d)
				LocIP[d] += scv.local_ip()[d];
		}
		VecScale(LocIP,LocIP,1.0/numVertices);
		rTrialSpace.shapes(shapes,LocIP);
		


		
		MathVector<dim> normal = 0.0;
		number Phi = 0.0;
		
		for (size_t sh=0;sh<numVertices;sh++)
		{
			Phi = (*u)(_C_, sh)*shapes[sh];
			number F = 4.0*Phi*(1.0 - Phi);
			F = Inter->fourth_root_reg(F, 1e-08);
			//F = pow(F,1.0);
			for(int d = 0; d < refDim; ++d)
			{
				normal[d] += m_new_normal[vVrt[sh]][d] * F *shapes[sh];
			}
			normal[dim-1] += 1e-09;


		}

		number normal_mag =  VecTwoNorm(normal);
		VecScale(normal,normal,1.0/normal_mag);
		
		
		for (size_t ip=0;ip<nip;ip++)
		{
			
			vValue[ip] = normal;
		}
		
		
			
	}; // evaluate

	void update(){
		//    get domain
		UG_LOG("Updating normal... \n");
		
		domain_type& domain = *m_u->domain().get();
		//    create Multiindex
		std::vector<DoFIndex> multInd;
		DimFV1Geometry<dim> geo;
		//    coord and vertex array
		MathVector<dim> coCoord[domain_traits<dim>::MaxNumVerticesOfElem];
		MathVector<dim> coGrad[domain_traits<dim>::MaxNumVerticesOfElem];
		Vertex* vVrt[domain_traits<dim>::MaxNumVerticesOfElem];

		//    get position accessor
		typedef typename domain_type::position_accessor_type position_accessor_type;
		const position_accessor_type& posAcc = domain.position_accessor();

		// set volume, tang and normal values to zero
		SetAttachmentValues(m_vol, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		SetAttachmentValues(m_new_normal, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		//SetAttachmentValues(m_old_normal, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		//SetAttachmentValues(m_tang, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		// compute pressure in vertices by averaging
		for(int si = 0; si < domain.subset_handler()->num_subsets(); ++si){
			ElemIterator iter = m_u->template begin<elem_type>(si);
			ElemIterator iterEnd = m_u->template end<elem_type>(si);
			for(  ;iter !=iterEnd; ++iter)
			{
				elem_type* elem = *iter;
				const size_t numVertices = elem->num_vertices();
				for(size_t i = 0; i < numVertices; ++i){
					vVrt[i] = elem->vertex(i);
					coCoord[i] = posAcc[vVrt[i]];
				};
				//    reference object id
				ReferenceObjectID roid = elem->reference_object_id();
				
				geo.update(elem, &(coCoord[0]), domain.subset_handler().get());
				
				// Lagrange 1 trial space
				const LocalShapeFunctionSet<dim>& rTrialSpace =
						LocalFiniteElementProvider::get<dim>(roid, LFEID(LFEID::LAGRANGE, dim, 1));

			//    Reference Mapping
				MathMatrix<dim, dim> JTInv;
				
				DimReferenceMapping<dim, dim>& mapping = ReferenceMappingProvider::get<dim, dim>(roid, coCoord);
				
			//    storage for shape function at ip
				MathVector<dim> GradC = 0.0;
				MathVector<dim> vLocGrad[numVertices];
				MathVector<dim> locGrad;
				MathVector<dim> LocIP = 0.0;
				
				
				for(size_t sh = 0; sh < numVertices; ++sh)
				{
					//     get current SCV
					const typename DimFV1Geometry<dim>::SCV& scv = geo.scv(sh);
				
					for(int d = 0; d < dim; ++d)
						LocIP[d] += scv.local_ip()[d];
				}
				VecScale(LocIP,LocIP,1.0/numVertices);
				
				//    evaluate at shapes at ip
				rTrialSpace.grads(vLocGrad, LocIP);
				//    compute grad at ip
				VecSet(locGrad, 0.0);
				for(size_t sh = 0; sh < numVertices; ++sh)
				{
					m_u->dof_indices(elem->vertex(sh), _C_, multInd);
					//    read value of index from vector
					number uVal = fmin(fmax(DoFRef(*m_u,multInd[0]),0.0),1.0);
					VecScaleAppend(locGrad, uVal, vLocGrad[sh]);
				}
				
				//    compute global grad
				mapping.jacobian_transposed_inverse(JTInv, LocIP);
				MatVecMult(GradC, JTInv, locGrad);
				
				
				
				
				for(size_t i = 0; i < numVertices; ++i){
					number scvVol = geo.scv(i).volume();
					
					m_vol[vVrt[i]]+=scvVol;
					
					for(int d1 = 0; d1 <dim; ++d1)
						m_new_normal[vVrt[i]][d1] += GradC[d1] * scvVol;
					
					
				}
			
			}
		}
		
		#ifdef UG_PARALLEL
			AttachmentAllReduce<Vertex> (*domain.grid(), m_aVol, PCL_RO_SUM);
			AttachmentAllReduce<Vertex> (*domain.grid(), m_aNewNormal, PCL_RO_SUM);
		#endif
		
		PeriodicBoundaryManager* pbm = (domain.grid())->periodic_boundary_manager();
		
		
		
		const number g0 = m_grad; // tune this
		MathVector<dim> vertical = 0.0;
		MathVector<dim> normal = 0.0;
		vertical[dim-1] = 1.0;
		
		// go over all vertices and average
		for(int si = 0; si < domain.subset_handler()->num_subsets(); ++si){
			VertexIterator iter = m_u->template begin<Vertex>(si);
			VertexIterator iterEnd = m_u->template end<Vertex>(si);
			for(  ;iter !=iterEnd; ++iter)
			{
				Vertex* vrt = *iter;
				if (pbm && pbm->is_slave(vrt)) continue;

				for(int d1 = 0; d1 <dim; ++d1)
					m_new_normal[vrt][d1] *= -1.0/m_vol[vrt];
				
				MathVector<dim> GradC = m_new_normal[vrt];
				
				const number Gmag = VecTwoNorm(GradC) + 1e-08;
				
				VecScale(GradC,GradC,1.0/Gmag);
				
				number delta = pow(m_vol[vrt],(number)1.0/(number)dim);
				number alpha =delta*Gmag;
				
				alpha =alpha*alpha / (alpha*alpha + g0*g0);
				
				
				VecScaleAdd( normal, alpha, GradC, 1.0-alpha, vertical);
				
				
				const number Normag = VecTwoNorm(normal) + 1e-09;
				
				VecScale(normal,normal,1.0/Normag);
				
				//const number
				
				//VecScaleAdd(m_new_normal[vrt],m_omega,m_new_normal[vrt],1-m_omega, m_old_normal[vrt]);
				m_old_normal[vrt] = normal;
				m_new_normal[vrt] = normal;
			}
		}

		// Transfer the final normals after averaging and normalization.
		transferToLowerLevels(m_new_normal);
		transferToLowerLevels(m_old_normal);
	}

private:
	static const size_t max_number_of_ips = 20;
	
	
	// Transfer a vector attachment to lower levels by vertex injection.
	void transferToLowerLevels(aVertexDimVector& aaData)
	{
		const size_t numLevels = m_spApproxSpace->num_levels();
		if (numLevels < 2) return;

		PeriodicBoundaryManager* pbm = m_grid->periodic_boundary_manager();
		const int numSubsets = m_spApproxSpace->domain()->subset_handler()->num_subsets();

		typedef DoFDistribution::traits<Vertex>::const_iterator LevelVertexIterator;

		// Complete each level before proceeding to the next coarser level.
		for (size_t fineLevel = numLevels - 1; fineLevel > 0; --fineLevel)
		{
			const size_t coarseLevel = fineLevel - 1;
			const DoFDistribution& lDD = *m_spApproxSpace->dof_distribution(GridLevel(coarseLevel, GridLevel::LEVEL));
			const MultiGrid& grid = *lDD.multi_grid();

			for (int si = 0; si < numSubsets; ++si)
			{
				LevelVertexIterator iter = lDD.template begin<Vertex>(si);
				LevelVertexIterator iterEnd = lDD.template end<Vertex>(si);

				for (; iter != iterEnd; ++iter)
				{
					Vertex* vertex = *iter;

					// Periodic slave values are accessed through their master.
					if (pbm && pbm->is_slave(vertex)) continue;

					const int numChildren = grid.num_children<Vertex>(vertex);

					if (numChildren == 0) continue;

					UG_COND_THROW(numChildren != 1,
								  "transferToLowerLevels: coarse vertex has "
								  << numChildren << " vertex children.");

					Vertex* child = grid.get_child<Vertex>(vertex, 0);

					UG_COND_THROW(child == NULL,
								  "transferToLowerLevels: child vertex is NULL.");

					aaData[vertex] = aaData[child];
				}
			}
		}
	}

public:
	virtual void operator() (MathVector<dim>& value,
							 const MathVector<dim>& globIP,
							 number time, int si) const
	{
		UG_THROW("Normal: Need element.");
	}

	virtual void operator() (MathVector<dim> vValue[],
							 const MathVector<dim> vGlobIP[],
							 number time, int si, const size_t nip) const
	{
		UG_THROW("Normal: Need element.");
	}

	virtual void compute(LocalVector* u, GridObject* elem,
						 const MathVector<dim> vCornerCoords[], bool bDeriv = false)
	{
		const int si = this->subset();
		for(size_t s = 0; s < this->num_series(); ++s)
			evaluate<dim>(this->values(s), this->ips(s), this->time(s), si,
						  elem, vCornerCoords, this->template local_ips<dim>(s),
						  this->num_ip(s), u);
	}

	virtual void compute(LocalVectorTimeSeries* u, GridObject* elem,
						 const MathVector<dim> vCornerCoords[], bool bDeriv = false)
	{
		const int si = this->subset();
		for(size_t s = 0; s < this->num_series(); ++s)
			evaluate<dim>(this->values(s), this->ips(s), this->time(s), si,
						  elem, vCornerCoords, this->template local_ips<dim>(s),
						  this->num_ip(s), &(u->solution(this->time_point(s))));
	}

	///    returns if provided data is continuous over geometric object boundaries
	virtual bool continuous() const {return false;}

	///    returns if grid function is needed for evaluation
	virtual bool requires_grid_fct() const {return true;}
};


/**
concept derived from grid_function_user_data.h
 */
template <typename TGridFunction>
class SlipVelocity
:     public StdUserData<SlipVelocity<TGridFunction>, MathVector<TGridFunction::dim>, TGridFunction::dim>,
	  virtual public INewtonUpdate
{
	///    domain type
	typedef typename TGridFunction::domain_type domain_type;

	///    algebra type
	typedef typename TGridFunction::algebra_type algebra_type;

	/// position accessor type
	typedef typename domain_type::position_accessor_type position_accessor_type;

	///    world dimension
	static const int dim = domain_type::dim;
	///    Pressure
	static const int _P_ = domain_type::dim;
	///    Pressure
	static const int _C_ = domain_type::dim+1;

	///    grid type
	typedef typename domain_type::grid_type grid_type;

	/// element type
	typedef typename TGridFunction::template dim_traits<dim>::grid_base_object elem_type;

	/// MathVector<dim> attachment
	typedef MathVector<dim> vecDim;
	typedef Attachment<vecDim> AMathVectorDim;

	/// attachment accessor
	typedef PeriodicAttachmentAccessor<Vertex,ANumber > aVertexNumber;
	typedef PeriodicAttachmentAccessor<Vertex,AMathVectorDim > aVertexDimVector;

	/// element iterator
	typedef typename TGridFunction::template dim_traits<dim>::const_iterator ElemIterator;

	/// vertex iterator
	typedef typename TGridFunction::template traits<Vertex>::const_iterator VertexIterator;

private:

	//    OldNormal attachment accessor (average normal in vertices)
	AMathVectorDim m_aOldNormal;
	aVertexDimVector m_old_normal;
	
	//    NewNormal attachment accessor (average normal in vertices)
	AMathVectorDim m_aNewNormal;
	aVertexDimVector m_new_normal;
	
	//  volume attachment accessor
	ANumber m_aVol;
	aVertexNumber m_vol;

	// level set grid function
	SmartPtr<TGridFunction> m_u;

	//    approximation space for level and surface grid
	SmartPtr<ApproximationSpace<domain_type> > m_spApproxSpace;

	//  grid
	grid_type* m_grid;
	
	number m_slope = 3e-02;
	number m_theta_cr = 34.0*3.1416/180.0;
	number m_vel = 0.15;

private:

	///    Data import for normal
	SmartPtr<CplUserData<MathVector<dim>,dim> > m_imNormal;
	Interface<dim>* Inter;
	
	int m_counter = -1;
	int m_skip_update = 0;
	bool m_bool_normal_given = false;

public:
	void set_normal(SmartPtr<CplUserData<MathVector<dim>, dim> > data)
	{
		m_imNormal = data;
		m_bool_normal_given = true;
		
	}
	void set_normal(number f_x)
	{
		SmartPtr<ConstUserVector<dim> > f(new ConstUserVector<dim>());
		for (int i=0;i<dim;i++){
			f->set_entry(i, f_x);
		}
		set_normal(f);
	}
	void set_normal(number f_x, number f_y)
	{
		if (dim!=2){
			UG_THROW("NavierStokes: Setting source vector of dimension 2"
					" to a Discretization for world dim " << dim);
		} else {
			SmartPtr<ConstUserVector<dim> > f(new ConstUserVector<dim>());
			f->set_entry(0, f_x);
			f->set_entry(1, f_y);
			set_normal(f);
		}
	}

	void set_normal(number f_x, number f_y, number f_z)
	{
		if (dim<3){
			UG_THROW("NavierStokes: Setting source vector of dimension 3"
					" to a Discretization for world dim " << dim);
		}
		else
		{
			SmartPtr<ConstUserVector<dim> > f(new ConstUserVector<dim>());
			f->set_entry(0, f_x);
			f->set_entry(1, f_y);
			f->set_entry(2, f_z);
			set_normal(f);
		}
	}
#ifdef UG_FOR_LUA
	void set_normal(const char* fctName)
	{
		set_normal(LuaUserDataFactory<MathVector<dim>, dim>::create(fctName));
	}
#endif
	
	void set_theta(number data)
	{
		m_theta_cr = data*3.1416/180.0;
	}
	void set_vel(number data)
	{
		m_vel = data;
	}
	void set_slope_limit(number data)
	{
		m_slope = data;
	}

	
	void set_phase_parameters(Interface<dim>* user)
	{
		if (!user) UG_THROW("Interface pointer is null!");
		if (!user->valid())
			UG_THROW("Interface parameters has not been initialized");
		Inter = user;
	}

public:
	/// constructor
	SlipVelocity(SmartPtr<ApproximationSpace<domain_type> > approxSpace,SmartPtr<TGridFunction> spGridFct){
		
		const size_t numFct = spGridFct->num_fct();
		if (numFct != dim+1 && numFct != dim+2 && numFct != dim+4)
			UG_THROW("NavierStokesMultiphase: Need exactly "<<dim+1<<", "<<dim+2<<" or "<<dim+4<<" functions");
		for (int d=0;d<dim+2;d++)
		{
			if (spGridFct->local_finite_element_id(d) != LFEID(LFEID::LAGRANGE, dim, 1)){
				UG_THROW("Component " << d << " in approximation space must be of Lagrange P1 type.");
			}
		}
		m_u = spGridFct;
		domain_type& domain = *m_u->domain().get();
		grid_type& grid = *domain.grid();
		m_grid = &grid;
		m_spApproxSpace = approxSpace;
		
		
		grid.template attach_to<Vertex>(m_aNewNormal);
		grid.template attach_to<Vertex>(m_aOldNormal);
		grid.template attach_to<Vertex>(m_aVol);
		
		m_new_normal.access(grid,m_aNewNormal);
		m_old_normal.access(grid,m_aOldNormal);
		m_vol.access(grid,m_aVol);
		// set all values to zero
		SetAttachmentValues(m_vol, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		SetAttachmentValues(m_new_normal, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		SetAttachmentValues(m_old_normal, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		
		//this->update();
	}

	virtual ~SlipVelocity(){};

	template <int refDim>
	inline void evaluate(MathVector<dim> vValue[],
						 const MathVector<dim> vGlobIP[],
						 number time, int si,
						 GridObject* elem,
						 const MathVector<dim> vCornerCoords[],
						 const MathVector<refDim> vLocIP[],
						 const size_t nip,
						 LocalVector* u,
						 const MathMatrix<refDim, dim>* vJT = NULL) const
	{
		if (!m_bool_normal_given)
			UG_THROW("SlipVel: Normal input not set and needed");
		UG_ASSERT(dynamic_cast<elem_type*>(elem) != NULL, "Unsupported element type");
		elem_type* element = static_cast<elem_type*>(elem);

		//    reference object id
		ReferenceObjectID roid = elem->reference_object_id();

		const size_t numVertices = element->num_vertices();
		const size_t MaxVertices = domain_traits<dim>::MaxNumVerticesOfElem;
		//    get domain of grid function
		const domain_type& domain = *m_u->domain().get();

		//    get position accessor
		typedef typename domain_type::position_accessor_type position_accessor_type;
		const position_accessor_type& posAcc = domain.position_accessor();

//        position_accessor_type aaPos = m_u->domain()->position_accessor();

		// coord and vertex array
		MathVector<dim> coCoord[numVertices];
		Vertex* vVrt[numVertices];
		DimFV1Geometry<dim> geo;

		for(size_t i = 0; i < numVertices; ++i){
			vVrt[i] = element->vertex(i);
			coCoord[i] = posAcc[vVrt[i]];
		};

		// evaluate finite volume geometry
		geo.update(elem, &(coCoord[0]), domain.subset_handler().get());

		// Lagrange 1 trial space
		const LocalShapeFunctionSet<refDim>& rTrialSpace =
				LocalFiniteElementProvider::get<refDim>(roid, LFEID(LFEID::LAGRANGE, refDim, 1));

		std::vector<number> shapes;
		

	//    storage for shape function at ip
		//MathVector<refDim> vLocGrad[numVertices];
		//MathVector<refDim> locGrad;

	//    Reference Mapping
		//MathMatrix<dim, refDim> JTInv;
		
		//DimReferenceMapping<refDim, dim>& mapping = ReferenceMappingProvider::get<refDim, dim>(roid, coCoord);
		
		std::vector<MathVector<dim> > vNormal(nip);
		(*m_imNormal)(&vNormal[0], vGlobIP, time, si, elem, vCornerCoords, vLocIP, nip, u, vJT);
		
		bool cut_elem=false;
		bool boolInside = false;
		Inter->cut_element(cut_elem,boolInside,  u,_C_);
		bool ComputeSlipVel =(cut_elem || boolInside || !boolInside)? true : false;
		
		for (size_t ip=0;ip<nip;ip++)
		{
			MathVector<dim> tang = 0.0;
			MathVector<dim> normal = 0.0;
			number Value = 0.0;
			const number eps_z = 1e-5;
			const number eps_slope = m_slope;
			
			
			if(ComputeSlipVel)
			{
				normal = vNormal[ip];
				number normal_mag = VecTwoNorm(normal);
				
				MathVector<dim> gravityDir = 0.0;
				gravityDir[dim-1] = -1.0;

				const number ng = VecProd(normal, gravityDir);

				for(int d = 0; d < dim; ++d)
					tang[d] = gravityDir[d] - ng*normal[d];
				
				
				number nxy2 = 0.0;
				for(int d = 0; d < dim-1; ++d)
					nxy2 += normal[d]*normal[d];

				number nxy = sqrt(nxy2);
				number nz = sqrt(normal[dim-1]*normal[dim-1] + eps_z*eps_z);
				number slope = nxy / nz;
				
				
				
				Value = slope - tan(m_theta_cr);
				Value = Inter->fourth_root_reg(Value, eps_slope);
				Value /= sqrt(1.0 + pow(slope,2.0));
				
				
				if(std::isnan(Value))
				{
					
					UG_LOG("  normal_mag = " <<normal_mag<<".\n");
					UG_LOG("  normal = " <<normal[0]<<"  "<<normal[1]<<".\n");
					
					UG_LOG("  normal0 = " <<m_new_normal[vVrt[0]][0]<<"  "<<m_new_normal[vVrt[0]][1]<<".\n");
					UG_LOG("  normal1 = " <<m_new_normal[vVrt[1]][0]<<"  "<<m_new_normal[vVrt[1]][1]<<".\n");
					UG_LOG("  normal2 = " <<m_new_normal[vVrt[2]][0]<<"  "<<m_new_normal[vVrt[2]][1]<<".\n");
					UG_LOG("  normal3 = " <<m_new_normal[vVrt[3]][0]<<"  "<<m_new_normal[vVrt[3]][1]<<".\n");
					
					UG_LOG("  shapes = " <<shapes[0]<<" .\n");
					UG_LOG("  shapes = " <<shapes[1]<<" .\n");
					UG_LOG("  shapes = " <<shapes[2]<<" .\n");
					UG_LOG("  shapes = " <<shapes[3]<<" .\n");
					
					
					
					
					UG_THROW("Non valid number SlipVel  Value = " <<Value<<"  slope = "<< slope <<"  nz = "<< nz <<"  nxy = "<< nxy <<"  tang_mag = "<<tang[0]<<"  "<<tang[1]<<" \n");
				}
				VecScale(tang,tang,m_vel*Value);
			}
			//vValue[ip] = normal;
			//MathVector<dim> W = 0.0; W[dim-1] = -6.85985 * sin(30*3.1416/180); W[dim-2] = 6.85985 * cos(30*3.1416/180);
			//tang[dim-1]=0.0;
			vValue[ip] = tang;
			
			
			
		}
		
		
			
	}; // evaluate

	void update(){
		/*
		if(m_counter>=0)
		{
			++m_counter;
			if( m_counter % (m_skip_update+1) != 0)
			{
				UG_LOG("Skipping...\n");
				return ;
			}
			else m_counter = 0;
		}else{m_counter = 0;}
		
		UG_LOG("Updating Slip Velocity... \n");
		//    get domain
		domain_type& domain = *m_u->domain().get();
		//    create Multiindex
		std::vector<DoFIndex> multInd;
		DimFV1Geometry<dim> geo;
		//    coord and vertex array
		MathVector<dim> coCoord[domain_traits<dim>::MaxNumVerticesOfElem];
		MathVector<dim> coGrad[domain_traits<dim>::MaxNumVerticesOfElem];
		Vertex* vVrt[domain_traits<dim>::MaxNumVerticesOfElem];

		//    get position accessor
		typedef typename domain_type::position_accessor_type position_accessor_type;
		const position_accessor_type& posAcc = domain.position_accessor();

		// set volume, tang and normal values to zero
		SetAttachmentValues(m_vol, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		SetAttachmentValues(m_new_normal, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		//SetAttachmentValues(m_old_normal, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		//SetAttachmentValues(m_tang, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		// compute pressure in vertices by averaging
		for(int si = 0; si < domain.subset_handler()->num_subsets(); ++si){
			ElemIterator iter = m_u->template begin<elem_type>(si);
			ElemIterator iterEnd = m_u->template end<elem_type>(si);
			for(  ;iter !=iterEnd; ++iter)
			{
				elem_type* elem = *iter;
				const size_t numVertices = elem->num_vertices();
				for(size_t i = 0; i < numVertices; ++i){
					vVrt[i] = elem->vertex(i);
					coCoord[i] = posAcc[vVrt[i]];
				};
				geo.update(elem, &(coCoord[0]), domain.subset_handler().get());
				for(size_t i = 0; i < numVertices; ++i){
					number scvVol = geo.scv(i).volume();
					const number eps_grad = 1e-04;
					MathVector<dim> GradC; VecSet(GradC,0.0);
					MathVector<dim> Normal; VecSet(Normal,0.0);
					MathVector<dim> nn; VecSet(nn,0.0); nn[dim-1] = -eps_grad;
					
					
					//    sum up contributions of each shape
					for(size_t sh = 0; sh < numVertices; ++sh)
					{
						m_u->dof_indices(elem->vertex(sh), _C_, multInd);
						//    read value of index from vector
						number uVal = DoFRef(*m_u,multInd[0]);
						//uVal = fmax(uVal, 0.0);
						//  Loop dimensions for derivative
						for(int d1 = 0; d1 <dim; ++d1)
						{
							GradC[d1] += uVal*geo.scv(i).global_grad(sh)[d1];
						}
					}
					
					const number grad_c_mag = VecTwoNorm(GradC);
					const number eps = 1e-01;
					const number p = 2.0;
					const number alpha = pow(grad_c_mag,p)/(pow(grad_c_mag,p) + eps) ;
					VecScaleAdd(GradC,alpha, GradC, 1.0,nn);
					
					m_vol[vVrt[i]]+=scvVol;
					
					for(int d1 = 0; d1 <dim; ++d1)
						m_new_normal[vVrt[i]][d1] += GradC[d1] * scvVol;
					
					
				}
			
			}
		}
		
		#ifdef UG_PARALLEL
			AttachmentAllReduce<Vertex> (*domain.grid(), m_aVol, PCL_RO_SUM);
			AttachmentAllReduce<Vertex> (*domain.grid(), m_aNewNormal, PCL_RO_SUM);
		#endif
		
		PeriodicBoundaryManager* pbm = (domain.grid())->periodic_boundary_manager();
		
		
		

		
		// go over all vertices and average
		for(int si = 0; si < domain.subset_handler()->num_subsets(); ++si){
			VertexIterator iter = m_u->template begin<Vertex>(si);
			VertexIterator iterEnd = m_u->template end<Vertex>(si);
			for(  ;iter !=iterEnd; ++iter)
			{
				Vertex* vrt = *iter;
				if (pbm && pbm->is_slave(vrt)) continue;

				for(int d1 = 0; d1 <dim; ++d1)
					m_new_normal[vrt][d1] /= m_vol[vrt];
				
				
				const number NormalMag = VecTwoNorm(m_new_normal[vrt]);
				
			
				VecScaleAdd(m_new_normal[vrt],-1.0*m_omega/NormalMag,m_new_normal[vrt],1-m_omega, m_old_normal[vrt]);
				m_old_normal[vrt] = m_new_normal[vrt];
				

				
			}
		}
		
		//this->transferToLowerLevels(m_new_normal,*m_spApproxSpace);
		//this->transferToLowerLevels(m_old_normal,*m_spApproxSpace);
		*/
		
	}

private:
	static const size_t max_number_of_ips = 20;

public:
	virtual void operator() (MathVector<dim>& value,
							 const MathVector<dim>& globIP,
							 number time, int si) const
	{
		UG_THROW("SlipVel: Need element.");
	}

	virtual void operator() (MathVector<dim> vValue[],
							 const MathVector<dim> vGlobIP[],
							 number time, int si, const size_t nip) const
	{
		UG_THROW("SlipVel: Need element.");
	}

	virtual void compute(LocalVector* u, GridObject* elem,
						 const MathVector<dim> vCornerCoords[], bool bDeriv = false)
	{
		const int si = this->subset();
		for(size_t s = 0; s < this->num_series(); ++s)
			evaluate<dim>(this->values(s), this->ips(s), this->time(s), si,
						  elem, vCornerCoords, this->template local_ips<dim>(s),
						  this->num_ip(s), u);
	}

	virtual void compute(LocalVectorTimeSeries* u, GridObject* elem,
						 const MathVector<dim> vCornerCoords[], bool bDeriv = false)
	{
		const int si = this->subset();
		for(size_t s = 0; s < this->num_series(); ++s)
			evaluate<dim>(this->values(s), this->ips(s), this->time(s), si,
						  elem, vCornerCoords, this->template local_ips<dim>(s),
						  this->num_ip(s), &(u->solution(this->time_point(s))));
	}

	///    returns if provided data is continuous over geometric object boundaries
	virtual bool continuous() const {return false;}

	///    returns if grid function is needed for evaluation
	virtual bool requires_grid_fct() const {return true;}
};

/**
concept derived from grid_function_user_data.h
 */
template <typename TGridFunction>
class SlipDiffusion
:     public StdUserData<SlipDiffusion<TGridFunction>, MathMatrix<TGridFunction::dim,TGridFunction::dim>, TGridFunction::dim>,
	  virtual public INewtonUpdate
{
	///    domain type
	typedef typename TGridFunction::domain_type domain_type;

	///    algebra type
	typedef typename TGridFunction::algebra_type algebra_type;

	/// position accessor type
	typedef typename domain_type::position_accessor_type position_accessor_type;

	///    world dimension
	static const int dim = domain_type::dim;
	///    Pressure
	static const int _P_ = domain_type::dim;
	///    Pressure
	static const int _C_ = domain_type::dim+1;

	///    grid type
	typedef typename domain_type::grid_type grid_type;

	/// element type
	typedef typename TGridFunction::template dim_traits<dim>::grid_base_object elem_type;

	/// MathVector<dim> attachment
	typedef MathVector<dim> vecDim;
	typedef Attachment<vecDim> AMathVectorDim;

	/// attachment accessor
	typedef PeriodicAttachmentAccessor<Vertex,ANumber > aVertexNumber;
	typedef PeriodicAttachmentAccessor<Vertex,AMathVectorDim > aVertexDimVector;

	/// element iterator
	typedef typename TGridFunction::template dim_traits<dim>::const_iterator ElemIterator;

	/// vertex iterator
	typedef typename TGridFunction::template traits<Vertex>::const_iterator VertexIterator;

private:

	//    Normal attachment accessor (average normal in vertices)
	AMathVectorDim m_aNewNormal;
	aVertexDimVector m_new_normal;
	
	//    Normal attachment accessor (average normal in vertices)
	AMathVectorDim m_aOldNormal;
	aVertexDimVector m_old_normal;

	//  volume attachment accessor
	ANumber m_aVol;
	aVertexNumber m_vol;

	// level set grid function
	SmartPtr<TGridFunction> m_u;

	//    approximation space for level and surface grid
	SmartPtr<ApproximationSpace<domain_type> > m_spApproxSpace;
	
	//  grid
	grid_type* m_grid;
	
	number m_slope = 3e-02;
	number m_grad = 0.1;
	number m_theta_cr = 34.0*3.1416/180.0;
	number m_diff = 0.15;
	bool m_bool_normal_given = false;

private:

	///    Data import for Diffusion source
	SmartPtr<CplUserData<MathMatrix<dim,dim>,dim> > m_imDiffusion;
	///    Data import for normal
	SmartPtr<CplUserData<MathVector<dim>,dim> > m_imNormal;
	Interface<dim>* Inter;
	
public:
	/////////// Source

	void set_diffusion(SmartPtr<CplUserData<MathMatrix<dim,dim>, dim> > data)
	{
		m_imDiffusion = data;
	}
	void set_diffusion(number f_x)
	{
		SmartPtr<ConstUserMatrix<dim,dim> > f(new ConstUserMatrix<dim,dim>());
		f->set_diag_tensor(f_x);
		set_diffusion(f);
	}
	void set_normal(SmartPtr<CplUserData<MathVector<dim>, dim> > data)
	{
		m_imNormal = data;
		m_bool_normal_given = true;
	}
	void set_normal(number f_x)
	{
		SmartPtr<ConstUserVector<dim> > f(new ConstUserVector<dim>());
		for (int i=0;i<dim;i++){
			f->set_entry(i, f_x);
		}
		set_normal(f);
	}
	void set_normal(number f_x, number f_y)
	{
		if (dim!=2){
			UG_THROW("NavierStokes: Setting source vector of dimension 2"
					" to a Discretization for world dim " << dim);
		} else {
			SmartPtr<ConstUserVector<dim> > f(new ConstUserVector<dim>());
			f->set_entry(0, f_x);
			f->set_entry(1, f_y);
			set_normal(f);
		}
	}

	void set_normal(number f_x, number f_y, number f_z)
	{
		if (dim<3){
			UG_THROW("NavierStokes: Setting source vector of dimension 3"
					" to a Discretization for world dim " << dim);
		}
		else
		{
			SmartPtr<ConstUserVector<dim> > f(new ConstUserVector<dim>());
			f->set_entry(0, f_x);
			f->set_entry(1, f_y);
			f->set_entry(2, f_z);
			set_normal(f);
		}
	}
#ifdef UG_FOR_LUA
	void set_normal(const char* fctName)
	{
		set_normal(LuaUserDataFactory<MathVector<dim>, dim>::create(fctName));
	}
#endif

	void set_theta(number data)
	{
		m_theta_cr = data*3.1416/180.0;
	}
	void set_diff(number data)
	{
		m_diff = data;
	}
	void set_slope_limit(number data)
	{
		m_slope = data;
	}
	void set_gradient_limit(number data)
	{
		m_grad = data;
	}
	
	void set_phase_parameters(Interface<dim>* user)
	{
		if (!user) UG_THROW("Interface pointer is null!");
		if (!user->valid())
			UG_THROW("Interface parameters has not been initialized");
		Inter = user;
	}

public:
	/// constructor
	SlipDiffusion(SmartPtr<ApproximationSpace<domain_type> > approxSpace,SmartPtr<TGridFunction> spGridFct){
		
		const size_t numFct = spGridFct->num_fct();
		if (numFct != dim+1 && numFct != dim+2 && numFct != dim+4)
			UG_THROW("NavierStokesMultiphase: Need exactly "<<dim+1<<", "<<dim+2<<" or "<<dim+4<<" functions");
		for (int d=0;d<dim+2;d++)
		{
			if (spGridFct->local_finite_element_id(d) != LFEID(LFEID::LAGRANGE, dim, 1)){
				UG_THROW("Component " << d << " in approximation space must be of Lagrange P1 type.");
			}
		}
		m_u = spGridFct;
		domain_type& domain = *m_u->domain().get();
		grid_type& grid = *domain.grid();
		m_grid = &grid;
		m_spApproxSpace = approxSpace;
		set_diffusion(0.0);
		

		grid.template attach_to<Vertex>(m_aNewNormal);
		grid.template attach_to<Vertex>(m_aOldNormal);
		grid.template attach_to<Vertex>(m_aVol);
		m_new_normal.access(grid,m_aNewNormal);
		m_old_normal.access(grid,m_aOldNormal);
		m_vol.access(grid,m_aVol);
		// set all values to zero
		SetAttachmentValues(m_vol, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		SetAttachmentValues(m_new_normal, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		SetAttachmentValues(m_old_normal, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		this->update();
	}

	virtual ~SlipDiffusion(){};

	template <int refDim>
	inline void evaluate(MathMatrix<dim,dim> vValue[],
						 const MathVector<dim> vGlobIP[],
						 number time, int si,
						 GridObject* elem,
						 const MathVector<dim> vCornerCoords[],
						 const MathVector<refDim> vLocIP[],
						 const size_t nip,
						 LocalVector* u,
						 const MathMatrix<refDim, dim>* vJT = NULL) const
	{
		if (!m_bool_normal_given)
			UG_THROW("SlipDiff: Normal input not set and needed");
		UG_ASSERT(dynamic_cast<elem_type*>(elem) != NULL, "Unsupported element type");
		elem_type* element = static_cast<elem_type*>(elem);

		//    reference object id
		ReferenceObjectID roid = elem->reference_object_id();

		const size_t numVertices = element->num_vertices();
		const size_t MaxVertices = domain_traits<dim>::MaxNumVerticesOfElem;
		//    get domain of grid function
		const domain_type& domain = *m_u->domain().get();

		//    get position accessor
		typedef typename domain_type::position_accessor_type position_accessor_type;
		const position_accessor_type& posAcc = domain.position_accessor();

//        position_accessor_type aaPos = m_u->domain()->position_accessor();

		// coord and vertex array
		MathVector<dim> coCoord[numVertices];
		Vertex* vVrt[numVertices];
		DimFV1Geometry<dim> geo;

		for(size_t i = 0; i < numVertices; ++i){
			vVrt[i] = element->vertex(i);
			coCoord[i] = posAcc[vVrt[i]];
		};

		// evaluate finite volume geometry
		geo.update(elem, &(coCoord[0]), domain.subset_handler().get());
		
		number delta = 0.0;
		for(size_t sh = 0; sh < numVertices; ++sh)
		{
			//     get current SCV
			const typename DimFV1Geometry<dim>::SCV& scv = geo.scv(sh);
			
			delta += scv.volume();
		}
		delta = pow(delta,(number)1.0/(number)dim);

		// Lagrange 1 trial space
		const LocalShapeFunctionSet<refDim>& rTrialSpace =
				LocalFiniteElementProvider::get<refDim>(roid, LFEID(LFEID::LAGRANGE, refDim, 1));
		
		

		
		(*m_imDiffusion)(vValue, vGlobIP, time, si, elem, vCornerCoords, vLocIP, nip, u, vJT);
		
		std::vector<MathVector<dim> > vNormal(nip);
		(*m_imNormal)(&vNormal[0], vGlobIP, time, si, elem, vCornerCoords, vLocIP, nip, u, vJT);
		
		bool cut_elem = false;
		bool boolInside = false;
		Inter->cut_element(cut_elem,boolInside, u, _C_);
		bool ComputeSlipDiff =(cut_elem || boolInside || !boolInside)? true : false;
		
		for (size_t ip=0;ip<nip;ip++)
		{
			MathVector<dim> normal = 0.0;
			MathVector<dim> tang = 0.0;
			number Value = 0.0;
			
			const number eps_z = 1e-5;
			const number eps_t = 1e-2;
			const number eps_slope = m_slope;
			const number eps_norm = 1e-8;
			const number eps_dir = 1e-5;
			
			
			if(ComputeSlipDiff)
			{



				normal = vNormal[ip];
				number nxy2 = 0.0;
				for(int d = 0; d < dim-1; ++d)
					nxy2 += normal[d]*normal[d];

				number nxy = sqrt(nxy2);
				number nz = sqrt(normal[dim-1]*normal[dim-1] + eps_z*eps_z);
				number slope =  nxy / nz;
				
				
				
				Value = slope - tan(m_theta_cr);
				Value = Inter->fourth_root_reg(Value, eps_slope);
				Value /= sqrt(1.0 + pow(slope,2.0));
				Value *= m_diff;
				
				

			}
			
			// Tangential diffusion tensor:
			//
			//      P = I - n \otimes n
			//
			// and
			//
			//      D = Value * P
			//
			for(int d1 = 0; d1 < dim; ++d1)
			{
				for(int d2 = 0; d2 < dim; ++d2)
				{
					number delta_ij = (d1 == d2) ? 1.0 : 0.0;

					vValue[ip](d1,d2) +=
					Value * (delta_ij - normal[d1]*normal[d2]) + 1e-9 * (normal[d1]*normal[d2]);
				}
			}
			
			
			if(std::isnan(Value) || Value <0.0)
			{
				UG_LOG("  Value = " <<Value<<".\n");
				//UG_LOG("  normal_mag = " <<normal_mag<<".\n");
				UG_LOG("  normal = " <<normal[0]<<"  "<<normal[1]<<".\n");
				
				UG_LOG("  normal0 = " <<m_new_normal[vVrt[0]][0]<<"  "<<m_new_normal[vVrt[0]][1]<<".\n");
				UG_LOG("  normal1 = " <<m_new_normal[vVrt[1]][0]<<"  "<<m_new_normal[vVrt[1]][1]<<".\n");
				UG_LOG("  normal2 = " <<m_new_normal[vVrt[2]][0]<<"  "<<m_new_normal[vVrt[2]][1]<<".\n");
				UG_LOG("  normal3 = " <<m_new_normal[vVrt[3]][0]<<"  "<<m_new_normal[vVrt[3]][1]<<".\n");
				
				
				
				//UG_THROW("Non valid number SlipVel  Value = " <<Value<<"  slope = "<< slope <<"  nz = "<< nz <<"  nxy = "<< nxy <<"  tang_mag = "<<tang[0]<<"  "<<tang[1]<<" \n");
			}
		
		}
		
		
			
	};

	void update(){/*
		//    get domain
		UG_LOG("Updating Slip Diffusion... \n");
		domain_type& domain = *m_u->domain().get();
		//    create Multiindex
		std::vector<DoFIndex> multInd;
		DimFV1Geometry<dim> geo;
		//    coord and vertex array
		MathVector<dim> coCoord[domain_traits<dim>::MaxNumVerticesOfElem];
		MathVector<dim> coGrad[domain_traits<dim>::MaxNumVerticesOfElem];
		Vertex* vVrt[domain_traits<dim>::MaxNumVerticesOfElem];

		//    get position accessor
		typedef typename domain_type::position_accessor_type position_accessor_type;
		const position_accessor_type& posAcc = domain.position_accessor();

		// set volume, tang and normal values to zero
		SetAttachmentValues(m_vol, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		SetAttachmentValues(m_new_normal, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		//SetAttachmentValues(m_old_normal, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		//SetAttachmentValues(m_tang, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		// compute pressure in vertices by averaging
		for(int si = 0; si < domain.subset_handler()->num_subsets(); ++si){
			ElemIterator iter = m_u->template begin<elem_type>(si);
			ElemIterator iterEnd = m_u->template end<elem_type>(si);
			for(  ;iter !=iterEnd; ++iter)
			{
				elem_type* elem = *iter;
				const size_t numVertices = elem->num_vertices();
				for(size_t i = 0; i < numVertices; ++i){
					vVrt[i] = elem->vertex(i);
					coCoord[i] = posAcc[vVrt[i]];
				};
				geo.update(elem, &(coCoord[0]), domain.subset_handler().get());
				for(size_t i = 0; i < numVertices; ++i){
					number scvVol = geo.scv(i).volume();
					const number eps_grad = 1e-04;
					MathVector<dim> GradC; VecSet(GradC,0.0);
					MathVector<dim> Normal; VecSet(Normal,0.0);
					MathVector<dim> nn; VecSet(nn,0.0); nn[dim-1] = -eps_grad;
					
					
					//    sum up contributions of each shape
					for(size_t sh = 0; sh < numVertices; ++sh)
					{
						m_u->dof_indices(elem->vertex(sh), _C_, multInd);
						//    read value of index from vector
						number uVal = DoFRef(*m_u,multInd[0]);
						//uVal = fmax(uVal, 0.0);
						//  Loop dimensions for derivative
						for(int d1 = 0; d1 <dim; ++d1)
						{
							GradC[d1] += uVal*geo.scv(i).global_grad(sh)[d1];
						}
					}
					
					const number grad_c_mag = VecTwoNorm(GradC);
					const number eps = 1e-01;
					const number p = 2.0;
					const number alpha = pow(grad_c_mag,p)/(pow(grad_c_mag,p) + eps) ;
					VecScaleAdd(GradC,alpha, GradC, 1.0,nn);
					
					m_vol[vVrt[i]]+=scvVol;
					
					for(int d1 = 0; d1 <dim; ++d1)
						m_new_normal[vVrt[i]][d1] += GradC[d1] * scvVol;
					
					
				}
			
			}
		}
		
		#ifdef UG_PARALLEL
			AttachmentAllReduce<Vertex> (*domain.grid(), m_aVol, PCL_RO_SUM);
			AttachmentAllReduce<Vertex> (*domain.grid(), m_aNewNormal, PCL_RO_SUM);
		#endif
		
		PeriodicBoundaryManager* pbm = (domain.grid())->periodic_boundary_manager();
		
		
		

		
		// go over all vertices and average
		for(int si = 0; si < domain.subset_handler()->num_subsets(); ++si){
			VertexIterator iter = m_u->template begin<Vertex>(si);
			VertexIterator iterEnd = m_u->template end<Vertex>(si);
			for(  ;iter !=iterEnd; ++iter)
			{
				Vertex* vrt = *iter;
				if (pbm && pbm->is_slave(vrt)) continue;

				for(int d1 = 0; d1 <dim; ++d1)
					m_new_normal[vrt][d1] /= m_vol[vrt];
				
				
				const number NormalMag = VecTwoNorm(m_new_normal[vrt]);
				
			
				VecScaleAdd(m_new_normal[vrt],-1.0*m_omega/NormalMag,m_new_normal[vrt],1-m_omega, m_old_normal[vrt]);
				m_old_normal[vrt] = m_new_normal[vrt];
				

				
			}
		}*/
		
	}

private:
	static const size_t max_number_of_ips = 20;

public:
	virtual void operator() (MathMatrix<dim,dim>& value,
							 const MathVector<dim>& globIP,
							 number time, int si) const
	{
		UG_THROW("SlipDiff: Need element.");
	}

	virtual void operator() (MathMatrix<dim,dim> vValue[],
							 const MathVector<dim> vGlobIP[],
							 number time, int si, const size_t nip) const
	{
		UG_THROW("SlipDiff: Need element.");
	}

	virtual void compute(LocalVector* u, GridObject* elem,
						 const MathVector<dim> vCornerCoords[], bool bDeriv = false)
	{
		const int si = this->subset();
		for(size_t s = 0; s < this->num_series(); ++s)
			evaluate<dim>(this->values(s), this->ips(s), this->time(s), si,
						  elem, vCornerCoords, this->template local_ips<dim>(s),
						  this->num_ip(s), u);
	}

	virtual void compute(LocalVectorTimeSeries* u, GridObject* elem,
						 const MathVector<dim> vCornerCoords[], bool bDeriv = false)
	{
		const int si = this->subset();
		for(size_t s = 0; s < this->num_series(); ++s)
			evaluate<dim>(this->values(s), this->ips(s), this->time(s), si,
						  elem, vCornerCoords, this->template local_ips<dim>(s),
						  this->num_ip(s), &(u->solution(this->time_point(s))));
	}

	///    returns if provided data is continuous over geometric object boundaries
	virtual bool continuous() const {return false;}

	///    returns if grid function is needed for evaluation
	virtual bool requires_grid_fct() const {return true;}
};


/**
concept derived from grid_function_user_data.h
 */
template <typename TGridFunction>
class RelativeVelocity
:     public StdUserData<RelativeVelocity<TGridFunction>, MathVector<TGridFunction::dim>, TGridFunction::dim>,
	  virtual public INewtonUpdate
{
	///    domain type
	typedef typename TGridFunction::domain_type domain_type;

	///    algebra type
	typedef typename TGridFunction::algebra_type algebra_type;

	/// position accessor type
	typedef typename domain_type::position_accessor_type position_accessor_type;

	///    world dimension
	static const int dim = domain_type::dim;
	///    Pressure
	static const int _P_ = domain_type::dim;
	///    Pressure
	static const int _C_ = domain_type::dim+1;

	///    grid type
	typedef typename domain_type::grid_type grid_type;

	/// element type
	typedef typename TGridFunction::template dim_traits<dim>::grid_base_object elem_type;

	/// MathVector<dim> attachment
	//typedef MathVector<dim> vecDim;
	//typedef Attachment<vecDim> AMathVectorDim;

	/// attachment accessor
	typedef PeriodicAttachmentAccessor<Vertex,ANumber > aVertexNumber;
	//typedef PeriodicAttachmentAccessor<Vertex,AMathVectorDim > aVertexDimVector;
	//typedef Grid::AttachmentAccessor<elem_type,ANumber > aElementNumber;
	
	/// element iterator
	typedef typename TGridFunction::template dim_traits<dim>::const_iterator ElemIterator;

	/// vertex iterator
	typedef typename TGridFunction::template traits<Vertex>::const_iterator VertexIterator;

private:

	//    Normal attachment accessor (average normal in vertices)
	
	//  volume attachment accessor
	ANumber m_aRelVel;
	aVertexNumber m_rel_vel;

	// level set grid function
	SmartPtr<TGridFunction> m_u;

	//    approximation space for level and surface grid
	SmartPtr<ApproximationSpace<domain_type> > m_spApproxSpace;

	//  grid
	grid_type* m_grid;
	
	// subset group
	SubsetGroup m_relVelZeroSg;
	

	private:

	///    Data import for source
	//SmartPtr<CplUserData<MathVector<dim>,dim> > m_imPsGrad;
	
	///    Data import for Viscosity
	SmartPtr<CplUserData<number,dim> > m_imMixViscosity;
	//bool m_bvisc = false;
	
	Interface<dim> iface;
	Interface<dim>* Inter = &iface;

	public:
	/////////// Particle Pressure Grad import

	/*void set_ps_grad(SmartPtr<CplUserData<MathVector<dim>, dim> > data)
	{
		m_imPsGrad = data;
	}

	void set_ps_grad(number f_x)
	{
		SmartPtr<ConstUserVector<dim> > f(new ConstUserVector<dim>());
		for (int i=0;i<dim;i++){
			f->set_entry(i, f_x);
		}
		set_ps_grad(f);
	}*/

	/*void set_viscosity(SmartPtr<CplUserData<number, dim> > data)
	{
		m_imMixViscosity = data;
		m_bvisc = true;
	}*/
	// set non-periodic boundaries so that viscosity can be set to zero there
	void setRelVelZeroBoundaries(const char* subsets){
		try{
			m_relVelZeroSg = m_u->subset_grp_by_name(subsets);
		}UG_CATCH_THROW("ERROR while parsing Subsets.");
	}
	
	void set_phase_parameters(Interface<dim>* user)
	{
		if (!user) UG_THROW("Interface pointer is null!");
		if (!user->valid())
			UG_THROW("Interface parameters has not been initialized");
		Inter = user;
	}

public:
	/// constructor
	RelativeVelocity(SmartPtr<ApproximationSpace<domain_type> > approxSpace,SmartPtr<TGridFunction> spGridFct){
		
		const size_t numFct = spGridFct->num_fct();
		if (numFct != dim+1 && numFct != dim+2 && numFct != dim+4)
			UG_THROW("NavierStokesMultiphase: Need exactly "<<dim+1<<", "<<dim+2<<" or "<<dim+4<<" functions");
		for (int d=0;d<dim+2;d++)
		{
			if (spGridFct->local_finite_element_id(d) != LFEID(LFEID::LAGRANGE, dim, 1)){
				UG_THROW("Component " << d << " in approximation space must be of Lagrange P1 type.");
			}
		}
		if (!Inter) UG_THROW("Interface pointer is null!");
		
		m_u = spGridFct;
		domain_type& domain = *m_u->domain().get();
		grid_type& grid = *domain.grid();
		m_grid = &grid;
		m_spApproxSpace = approxSpace;
		
		//set_ps_grad(0.0);
		
		grid.template attach_to<Vertex>(m_aRelVel);
		
		m_rel_vel.access(grid,m_aRelVel);

		SetAttachmentValues(m_rel_vel, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 6.9);
		
		//this->update();
	}

	virtual ~RelativeVelocity(){};

	template <int refDim>
	inline void evaluate(MathVector<dim> vValue[],
						 const MathVector<dim> vGlobIP[],
						 number time, int si,
						 GridObject* elem,
						 const MathVector<dim> vCornerCoords[],
						 const MathVector<refDim> vLocIP[],
						 const size_t nip,
						 LocalVector* u,
						 const MathMatrix<refDim, dim>* vJT = NULL) const
	{
		/*if(!m_bvisc)
			UG_THROW("RelativeVelocity StdUserData: Dynamic viscosity required");*/
			
		UG_ASSERT(dynamic_cast<elem_type*>(elem) != NULL, "Unsupported element type");
		elem_type* element = static_cast<elem_type*>(elem);

		//    reference object id
		ReferenceObjectID roid = elem->reference_object_id();

		const size_t numVertices = element->num_vertices();
		const size_t MaxVertices = domain_traits<dim>::MaxNumVerticesOfElem;
		//    get domain of grid function
		const domain_type& domain = *m_u->domain().get();

		//    get position accessor
		typedef typename domain_type::position_accessor_type position_accessor_type;
		const position_accessor_type& posAcc = domain.position_accessor();

		// coord and vertex array
		MathVector<dim> coCoord[MaxVertices];
		Vertex* vVrt[MaxVertices];
		DimFV1Geometry<dim> geo;

		for(size_t i = 0; i < numVertices; ++i){
			vVrt[i] = element->vertex(i);
			coCoord[i] = posAcc[vVrt[i]];
		};

		// evaluate finite volume geometry
		try{
			geo.update(elem, &(coCoord[0]), domain.subset_handler().get());
		}
		UG_CATCH_THROW("RelativeVel Export Parameter::evaluate:"
					   " Cannot update Finite Volume Geometry.");
		
		// Lagrange 1 trial space
		const LocalShapeFunctionSet<refDim>& rTrialSpace =
				LocalFiniteElementProvider::get<refDim>(roid, LFEID(LFEID::LAGRANGE, refDim, 1));

		std::vector<number> shapes;

		
		

		
		
		const number gy = Inter->gravity();
		const number rho_s = Inter->Density_s();
		const number rho_a =Inter->Density_a();
		const number dp =Inter->diameter();
		

		/*number  vViscosity[numVertices];
		(*m_imMixViscosity)(vViscosity, geo.scv_global_ips(), time, si, elem, coCoord, geo.scv_local_ips(), numVertices, u , NULL);*/
		
		number RelVelNodes[numVertices];
		
		for (size_t sh=0;sh<numVertices;sh++)
		{
			number W = m_rel_vel[vVrt[sh]];
			//size_t iter = 0;
			//Inter->RelVel(W,  iter,    (*u)(_C_,sh),   rho_a, rho_a, dp, rho_s,  fabs(gy));
			RelVelNodes[sh] = W;
		}
	
		
		for (size_t ip=0;ip<nip;ip++)
		{
			rTrialSpace.shapes(shapes,vLocIP[ip]);
			
			number W = 0.0;
			for (size_t sh=0;sh<numVertices;sh++)
				W += RelVelNodes[sh]*shapes[sh];

				
			MathVector<dim> RelVel; VecSet(RelVel,0.0);
			
			
			RelVel[dim-1] = -W;
			vValue[ip] = RelVel;
			
		}
		
	}; // evaluate

	void update(){
		//    get domain
		
		UG_LOG("Updating Relative Velocity... \n");
		domain_type& domain = *m_u->domain().get();
		//    create Multiindex
		std::vector<DoFIndex> multInd;
		DimFV1Geometry<dim> geo;
		//    coord and vertex array
		MathVector<dim> coCoord[domain_traits<dim>::MaxNumVerticesOfElem];
		MathVector<dim> coGrad[domain_traits<dim>::MaxNumVerticesOfElem];
		Vertex* vVrt[domain_traits<dim>::MaxNumVerticesOfElem];

		//    get position accessor
		typedef typename domain_type::position_accessor_type position_accessor_type;
		const position_accessor_type& posAcc = domain.position_accessor();

		
		const number gy = Inter->gravity();
		const number rho_s = Inter->Density_s();
		const number rho_a =Inter->Density_a();
		const number dp =Inter->diameter();


		for(int si = 0; si < domain.subset_handler()->num_subsets(); ++si){
			ElemIterator iter = m_u->template begin<elem_type>(si);
			ElemIterator iterEnd = m_u->template end<elem_type>(si);
			for(  ;iter !=iterEnd; ++iter)
			{
				elem_type* elem = *iter;
				static const int refDim = elem_type::dim;
				const size_t numVertices = elem->num_vertices();
				for(size_t i = 0; i < numVertices; ++i){
					vVrt[i] = elem->vertex(i);
					coCoord[i] = posAcc[vVrt[i]];
				};
				
				//	create storage
				LocalIndices ind;
				LocalVector localU;

				// 	get global indices
				m_u->indices(elem, ind);
				// 	adapt local algebra
				localU.resize(ind);

				// 	read local values of u
				GetLocalVector(localU, *m_u);
				
				
				geo.update(elem, &(coCoord[0]), domain.subset_handler().get());
				
				/*number vViscosity[numVertices];
				(*m_imMixViscosity)(vViscosity, geo.scv_global_ips(), 0, si, elem, coCoord, geo.scv_local_ips(), geo.num_scv(), &localU, NULL);*/
				
				
				
				for(size_t i = 0; i < numVertices; ++i)
				{

					m_u->dof_indices(elem->vertex(i), _C_, multInd);
					//    read value of index from vector
					number uVal = DoFRef(*m_u,multInd[0]);
						

					
					number Ws = m_rel_vel[vVrt[i]];
					
					size_t iter = 0;

					Inter->RelVel(Ws,  iter,  uVal,   rho_a, rho_a, dp, rho_s,  fabs(gy));
					
					m_rel_vel[vVrt[i]] = Ws;
					
					
				}
			}
		}
		
	}

private:
	static const size_t max_number_of_ips = 20;

public:
	virtual void operator() (MathVector<dim>& value,
							 const MathVector<dim>& globIP,
							 number time, int si) const
	{
		UG_THROW("RelativeVelocity: Need element.");
	}

	virtual void operator() (MathVector<dim> vValue[],
							 const MathVector<dim> vGlobIP[],
							 number time, int si, const size_t nip) const
	{
		UG_THROW("RelativeVelocity: Need element.");
	}

	virtual void compute(LocalVector* u, GridObject* elem,
						 const MathVector<dim> vCornerCoords[], bool bDeriv = false)
	{
		const int si = this->subset();
		for(size_t s = 0; s < this->num_series(); ++s)
			evaluate<dim>(this->values(s), this->ips(s), this->time(s), si,
						  elem, vCornerCoords, this->template local_ips<dim>(s),
						  this->num_ip(s), u);
	}

	virtual void compute(LocalVectorTimeSeries* u, GridObject* elem,
						 const MathVector<dim> vCornerCoords[], bool bDeriv = false)
	{
		const int si = this->subset();
		for(size_t s = 0; s < this->num_series(); ++s)
			evaluate<dim>(this->values(s), this->ips(s), this->time(s), si,
						  elem, vCornerCoords, this->template local_ips<dim>(s),
						  this->num_ip(s), &(u->solution(this->time_point(s))));
	}

	///    returns if provided data is continuous over geometric object boundaries
	virtual bool continuous() const {return false;}

	///    returns if grid function is needed for evaluation
	virtual bool requires_grid_fct() const {return true;}
};

template <typename TGridFunction>
class RelaxedParticleViscosity:
	public StdUserData<RelaxedParticleViscosity<TGridFunction>, number, TGridFunction::dim>,
	virtual public INewtonUpdate
{
	///    domain type
	typedef typename TGridFunction::domain_type domain_type;

	///    algebra type
	typedef typename TGridFunction::algebra_type algebra_type;

	/// position accessor type
	typedef typename domain_type::position_accessor_type position_accessor_type;

	///    world dimension
	static const int dim = domain_type::dim;
	///    Pressure
	static const int _P_ = domain_type::dim;
	///    Vol of fraction
	static const int _C_ = domain_type::dim+1;

	///    grid type
	typedef typename domain_type::grid_type grid_type;

	/// element type
	typedef typename TGridFunction::template dim_traits<dim>::grid_base_object elem_type;

	/// MathVector<dim> attachment
	//        typedef MathVector<dim> vecDim;
	//        typedef Attachment<vecDim> AMathVectorDim;

	/// attachment accessor
	typedef PeriodicAttachmentAccessor<Vertex,ANumber > aVertexNumber;

	/// element iterator
	typedef typename TGridFunction::template dim_traits<dim>::const_iterator ElemIterator;

	/// vertex iterator
	typedef typename TGridFunction::template traits<Vertex>::const_iterator VertexIterator;

private:

	
	//    Kinetic viscosity attachment accessor (New)
	ANumber m_aShearRate;
	aVertexNumber m_shear_rate;
	
	//    Kinetic viscosity attachment accessor (New)
	ANumber m_aViscNew;
	aVertexNumber m_visc_new;
	
	//    Kinetic viscosity attachment accessor (Old)
	ANumber m_aViscOld;
	aVertexNumber m_visc_old;

	//  volume attachment accessor
	ANumber m_aVol;
	aVertexNumber m_vol;

	// level set grid function
	SmartPtr<TGridFunction> m_u;

	//    approximation space for level and surface grid
	SmartPtr<ApproximationSpace<domain_type> > m_spApproxSpace;

	//  grid
	grid_type* m_grid;

private:

	
	Interface<dim> iface;
	Interface<dim>* Inter = &iface;

	int m_counter, m_skip_update;
	float m_relaxation_factor;
	bool m_bRelaxation;
	

public:
	
	
	void set_phase_parameters(Interface<dim>* user)
	{
		if (!user) UG_THROW("Interface pointer is null!");
		if (!user->valid())
			UG_THROW("Interface parameters has not been initialized");
		Inter = user;
	}
	void set_relaxation_parameters(bool bRelaxation, float relaxation_factor, int skip_update)
	{
		m_skip_update = skip_update;
		m_relaxation_factor = relaxation_factor;
		m_bRelaxation = bRelaxation;
		if (m_relaxation_factor < 0.0) UG_THROW("Invalid Relaxation factor!");
		if (!m_bRelaxation) m_relaxation_factor = 1.0;
		
	}

public:
	/// constructor
	RelaxedParticleViscosity(SmartPtr<ApproximationSpace<domain_type> > approxSpace,SmartPtr<TGridFunction> spGridFct)
	{
		
		const size_t numFct = spGridFct->num_fct();
		if (numFct != dim+1 && numFct != dim+2 && numFct != dim+4)
			UG_THROW("NavierStokesMultiphase: Need exactly "<<dim+1<<", "<<dim+2<<" or "<<dim+4<<" functions");
		for (int d=0;d<dim+2;d++)
		{
			if (spGridFct->local_finite_element_id(d) != LFEID(LFEID::LAGRANGE, dim, 1)){
				UG_THROW("Component " << d << " in approximation space must be of Lagrange P1 type.");
			}
		}
		if (!Inter) UG_THROW("Interface pointer is null!");

		m_u = spGridFct;
		domain_type& domain = *m_u->domain().get();
		grid_type& grid = *domain.grid();
		m_grid = &grid;
		m_spApproxSpace = approxSpace;
		
		m_counter = -1;
		
		grid.template attach_to<Vertex>(m_aShearRate);
		grid.template attach_to<Vertex>(m_aViscNew);
		grid.template attach_to<Vertex>(m_aViscOld);
		grid.template attach_to<Vertex>(m_aVol);
		
		m_shear_rate.access(grid,m_aShearRate);
		m_visc_new.access(grid,m_aViscNew);
		m_visc_old.access(grid,m_aViscOld);
		m_vol.access(grid,m_aVol);
		
		// set all values to zero
		SetAttachmentValues(m_vol, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		SetAttachmentValues(m_shear_rate, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		SetAttachmentValues(m_visc_new, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		SetAttachmentValues(m_visc_old, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);

		this->update();
	}

	virtual ~RelaxedParticleViscosity(){};

	template <int refDim>
	inline void evaluate(number vValue[],
						 const MathVector<dim> vGlobIP[],
						 number time, int si,
						 GridObject* elem,
						 const MathVector<dim> vCornerCoords[],
						 const MathVector<refDim> vLocIP[],
						 const size_t nip,
						 LocalVector* u,
						 const MathMatrix<refDim, dim>* vJT = NULL) const
	{
		UG_ASSERT(dynamic_cast<elem_type*>(elem) != NULL, "Unsupported element type");
		elem_type* element = static_cast<elem_type*>(elem);

		//    reference object id
		ReferenceObjectID roid = elem->reference_object_id();

		const size_t numVertices = element->num_vertices();
		//    get domain of grid function
		const domain_type& domain = *m_u->domain().get();

		//    get position accessor
		typedef typename domain_type::position_accessor_type position_accessor_type;
		const position_accessor_type& posAcc = domain.position_accessor();


		// coord and vertex array
		MathVector<dim> coCoord[domain_traits<dim>::MaxNumVerticesOfElem];
		Vertex* vVrt[domain_traits<dim>::MaxNumVerticesOfElem];
		DimFV1Geometry<dim> geo;

		for(size_t i = 0; i < numVertices; ++i){
			vVrt[i] = element->vertex(i);
			coCoord[i] = posAcc[vVrt[i]];
		};

		// evaluate finite volume geometry
		try{
			geo.update(elem, &(coCoord[0]), domain.subset_handler().get());
		}
		UG_CATCH_THROW("RelativeVel Export Parameter::evaluate:"
					   " Cannot update Finite Volume Geometry.");


		// Lagrange 1 trial space
		const LocalShapeFunctionSet<refDim>& rTrialSpace =
				LocalFiniteElementProvider::get<refDim>(roid, LFEID(LFEID::LAGRANGE, refDim, 1));

		std::vector<number> shapes;

		
		bool bAverageVisc = true;
		bool bAverageHarmonic = false;
		number AveValue = 0.0;
		
		if(bAverageVisc)
		{
			number value_new = 0.0;
			number value_old = 0.0;
			if(bAverageHarmonic)
			{
				UG_THROW("Harmonic Averaged Viscosity  non implemented.");
			}
			else
			{	number vol = 0.0;
				for (size_t sh=0;sh<numVertices;sh++)
				{
					value_new += geo.scv(sh).volume() * m_visc_new[vVrt[sh]];
					value_old += geo.scv(sh).volume() * m_visc_old[vVrt[sh]];
					vol += geo.scv(sh).volume();
				}
				value_new =  value_new / vol;
				value_old = value_old / vol;

			}
			
			AveValue = m_relaxation_factor * value_new +  (1.0 - m_relaxation_factor) * value_old;
		}

		for (size_t ip=0;ip<nip;ip++)
		{
			if(bAverageVisc)
				vValue[ip] = AveValue;
			else
			{
				
				number value_new = 0.0;
				number value_old = 0.0;
				rTrialSpace.shapes(shapes,vLocIP[ip]);
				for (size_t sh=0;sh<numVertices;sh++)
				{
					value_new += m_visc_new[vVrt[sh]]*shapes[sh];
					value_old += m_visc_old[vVrt[sh]]*shapes[sh];
				}

				vValue[ip] = m_relaxation_factor * value_new + (1.0 - m_relaxation_factor) * value_old;
			}
			
		}
		
		
		
			
	}; // evaluate

	void update(){
		//    get domain
		if(m_counter>=0)
		{
			++m_counter;
			if( m_counter % (m_skip_update+1) != 0)
			{
				//UG_LOG("Skipping...\n");
				return ;
			}
			else m_counter = 0;
		}
		
		UG_LOG("Updating Relaxed Viscosity...\n");
		
		domain_type& domain = *m_u->domain().get();
		//    create Multiindex
		std::vector<DoFIndex> multInd;
		DimFV1Geometry<dim> geo;
		//    coord and vertex array
		MathVector<dim> coCoord[domain_traits<dim>::MaxNumVerticesOfElem];
		MathVector<dim> coGrad[domain_traits<dim>::MaxNumVerticesOfElem];
		Vertex* vVrt[domain_traits<dim>::MaxNumVerticesOfElem];

		//    get position accessor
		typedef typename domain_type::position_accessor_type position_accessor_type;
		const position_accessor_type& posAcc = domain.position_accessor();
		
		// set volume and p values to zero
		SetAttachmentValues(m_vol, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		SetAttachmentValues(m_shear_rate, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		//SetAttachmentValues(m_visc_new, m_u->template begin<Vertex>(), m_u->template end<Vertex>(), 0);
		// compute pressure in vertices by averaging
		for(int si = 0; si < domain.subset_handler()->num_subsets(); ++si){
			ElemIterator iter = m_u->template begin<elem_type>(si);
			ElemIterator iterEnd = m_u->template end<elem_type>(si);
			for(  ;iter !=iterEnd; ++iter)
			{
				elem_type* elem = *iter;
				const size_t numVertices = elem->num_vertices();
				for(size_t i = 0; i < numVertices; ++i){
					vVrt[i] = elem->vertex(i);
					coCoord[i] = posAcc[vVrt[i]];
				};
				geo.update(elem, &(coCoord[0]), domain.subset_handler().get());
				for(size_t i = 0; i < numVertices; ++i)
				{
					number scvVol = geo.scv(i).volume();
					m_vol[vVrt[i]]+=scvVol;
					
					MathMatrix<dim,dim> VelGrad; MatSet(VelGrad,0.0);
					
					//    sum up contributions of each shape
					for(size_t sh = 0; sh < numVertices; ++sh)
					{
						//  Loop dimensions for derivative
						for(int d1 = 0; d1 <dim; ++d1)
						{
							m_u->dof_indices(elem->vertex(sh), d1, multInd);
							//    read value of index from vector
							number uVal = DoFRef(*m_u,multInd[0]);
						//  Loop dimensions for direction
							for(int d2 = 0; d2 < dim; ++d2)
							{
								VelGrad(d1, d2) += uVal*geo.scv(i).global_grad(sh)[d2];
							}
						}
					}
					number gamma=0.0;
					// compute inner sum
					for(int d1 = 0; d1 < dim; ++d1)
					{
						for(int d2 = 0; d2 < dim; ++d2)
						{
							gamma += pow((VelGrad(d1,d2) + VelGrad(d2,d1)),2);
						}
					}
					
					gamma =sqrt((0.5*gamma));
					
					
					m_shear_rate[vVrt[i]] += gamma * scvVol;
					
				}
			}
		}
		
		#ifdef UG_PARALLEL
			AttachmentAllReduce<Vertex> (*domain.grid(), m_aVol, PCL_RO_SUM);
			AttachmentAllReduce<Vertex> (*domain.grid(), m_aShearRate, PCL_RO_SUM);
		#endif
	
		PeriodicBoundaryManager* pbm = (domain.grid())->periodic_boundary_manager();
		// go over all vertices and average
		for(int si = 0; si < domain.subset_handler()->num_subsets(); ++si){
			VertexIterator iter = m_u->template begin<Vertex>(si);
			VertexIterator iterEnd = m_u->template end<Vertex>(si);
			
			for(  ;iter !=iterEnd; ++iter)
			{
				Vertex* vrt = *iter;
				
				if (pbm && pbm->is_slave(vrt)) continue;
				
				m_shear_rate[vrt] /= m_vol[vrt];
	
				number C_value, mu_s, Dmu_s, gamma_average;
				number mu_eins = 0.0;
				number Dmu_eins = 0.0;

				m_u->dof_indices(vrt, _C_, multInd);
				C_value=DoFRef(*m_u,multInd[0]);
				gamma_average = m_shear_rate[vrt];


				//Inter->MU_I_Viscosity( mu_s, Dmu_s,gamma_average, C_value, false);
				number DmuGamma = 0.0;
				Inter->MU_I_Viscosity(mu_s, Dmu_s, DmuGamma,gamma_average, C_value, false, false);
				//Inter->Einstein_viscosity( mu_eins, Dmu_eins, C_value, false);
				
				if (m_counter<0)
				{
					m_visc_old[vrt] = mu_s;
					m_counter = 0;
				}
				else
					m_visc_old[vrt] = m_visc_new[vrt];
				
				m_visc_new[vrt] = mu_s;

				
				
			}
			
		}
		
	}

		  private:
	static const size_t max_number_of_ips = 20;

		  public:
	virtual void operator() (number& value,
							 const MathVector<dim>& globIP,
							 number time, int si) const
	{
		UG_THROW("ShearStressUserData: Need element.");
	}

	virtual void operator() (number vValue[],
							 const MathVector<dim> vGlobIP[],
							 number time, int si, const size_t nip) const
	{
		UG_THROW("ShearStress: Need element.");
	}

	virtual void compute(LocalVector* u, GridObject* elem,
						 const MathVector<dim> vCornerCoords[], bool bDeriv = false)
	{
		const int si = this->subset();
		for(size_t s = 0; s < this->num_series(); ++s)
			evaluate<dim>(this->values(s), this->ips(s), this->time(s), si,
						  elem, vCornerCoords, this->template local_ips<dim>(s),
						  this->num_ip(s), u);
	}

	virtual void compute(LocalVectorTimeSeries* u, GridObject* elem,
						 const MathVector<dim> vCornerCoords[], bool bDeriv = false)
	{
		const int si = this->subset();
		for(size_t s = 0; s < this->num_series(); ++s)
			evaluate<dim>(this->values(s), this->ips(s), this->time(s), si,
						  elem, vCornerCoords, this->template local_ips<dim>(s),
						  this->num_ip(s), &(u->solution(this->time_point(s))));
	}

	///    returns if provided data is continuous over geometric object boundaries
	virtual bool continuous() const {return false;}

	///    returns if grid function is needed for evaluation
	virtual bool requires_grid_fct() const {return true;}
};




} // namespace NavierStokes
} // end namespace ug


#endif /* __H__UG__PLUGINS__NAVIER_STOKES__INCOMPRESSIBLE__FV1__SHEAR_STRESS__ */
