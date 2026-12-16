/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2026 CNRS, UGA, Grenoble INP
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of roughWallFunctions, a library of rough-wall
    boundary conditions for OpenFOAM.

    roughWallFunctions is free software: you can redistribute it and/or
    modify it under the terms of the GNU General Public License as
    published by the Free Software Foundation, either version 3 of the
    License, or (at your option) any later version.

    roughWallFunctions is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
    General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with roughWallFunctions.  If not, see
    <http://www.gnu.org/licenses/>.

Namespace
    Foam::roughWall

Description
    Helpers shared by the rough-wall boundary conditions of this library:
    reading the roughness height and the Aupoix correlation, checking the
    patch type, looking up the turbulence model, the friction velocity from
    the wall shear stress and the modified hydrodynamic roughness of Knopp
    et al. (2009).

SourceFiles
    roughWallFunctionTools.H

\*---------------------------------------------------------------------------*/

#ifndef roughWallFunctionTools_H
#define roughWallFunctionTools_H

#include "dictionary.H"
#include "fvPatchFields.H"
#include "turbulenceModel.H"
#include "wallFvPatch.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace roughWall
{

//- Read the equivalent sand-grain roughness height kn (required, >= 0)
inline scalar readKn(const dictionary& dict)
{
    const scalar kn = dict.get<scalar>("kn");

    if (kn < 0)
    {
        FatalIOErrorInFunction(dict)
            << "Roughness height kn must be non-negative, current value: "
            << kn << nl
            << exit(FatalIOError);
    }

    return kn;
}


//- Read the correlation of the Aupoix (2015) conditions: Nikuradse
//  (default) or Colebrook
inline word readAupoixCorrelation(const dictionary& dict)
{
    const word correlation =
        dict.getOrDefault<word>("correlation", "Nikuradse");

    if (correlation != "Nikuradse" && correlation != "Colebrook")
    {
        FatalIOErrorInFunction(dict)
            << "Unknown correlation " << correlation << nl
            << "    Valid correlations: (Nikuradse Colebrook)" << nl
            << exit(FatalIOError);
    }

    return correlation;
}


//- Abort unless the patch is a wall
inline void checkWallPatch(const fvPatch& p)
{
    if (not isA<wallFvPatch>(p))
    {
        FatalErrorInFunction
            << "Invalid wall function specification" << nl
            << "    Patch type for patch " << p.name()
            << " must be wall" << nl
            << "    Current patch type is " << p.type() << nl << endl
            << abort(FatalError);
    }
}


//- The turbulence model of the phase the field belongs to
inline const turbulenceModel& turbulence(const fvPatchScalarField& pf)
{
    return pf.db().lookupObject<turbulenceModel>
    (
        IOobject::groupName
        (
            turbulenceModel::propertiesName,
            pf.internalField().group()
        )
    );
}


//- Friction velocity on the faces of patch patchi,
//  sqrt((nu_t + nu)|dU/dn|), bounded below by 1e-6 m/s
inline tmp<scalarField> frictionVelocity
(
    const turbulenceModel& turbModel,
    const label patchi
)
{
    const fvPatchVectorField& Uw = turbModel.U().boundaryField()[patchi];

    return max
    (
        scalar(1e-6),
        sqrt((turbModel.nut(patchi) + turbModel.nu(patchi))*mag(Uw.snGrad()))
    );
}


//- Modified hydrodynamic roughness of Knopp et al. (2009):
//  d0~ = 0.03 kn min(1, (ks+/30)^2/3) min(1, (ks+/45)^1/4)
//        min(1, (ks+/60)^1/4)
inline scalar d0Tilde(const scalar kn, const scalar knPlus)
{
    return 0.03*kn
       *min(scalar(1), pow(knPlus/30, 2.0/3.0))
       *min(scalar(1), pow(knPlus/45, 0.25))
       *min(scalar(1), pow(knPlus/60, 0.25));
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace roughWall
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
