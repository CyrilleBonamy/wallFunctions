/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2011-2016 OpenFOAM Foundation
     \\/     M anipulation  | Copyright (C) 2025-2026 CNRS, UGA, Grenoble INP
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

\*---------------------------------------------------------------------------*/

#include "leeOmegaWallFunctionFvPatchScalarField.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "roughWallFunctionTools.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

void leeOmegaWallFunctionFvPatchScalarField::writeLocalEntries(Ostream& os)
const
{
    os.writeEntry("kn", kn_);
    os.writeEntryIfDifferent<scalar>("beta1", 0.075, beta1_);
    wallCoeffs_.writeEntries(os);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

leeOmegaWallFunctionFvPatchScalarField::
leeOmegaWallFunctionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchField<scalar>(p, iF),
    kn_(1e-6),
    beta1_(0.075),
    wallCoeffs_()
{
    roughWall::checkWallPatch(patch());
}


leeOmegaWallFunctionFvPatchScalarField::
leeOmegaWallFunctionFvPatchScalarField
(
    const leeOmegaWallFunctionFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchField<scalar>(ptf, p, iF, mapper),
    kn_(ptf.kn_),
    beta1_(ptf.beta1_),
    wallCoeffs_(ptf.wallCoeffs_)
{
    roughWall::checkWallPatch(patch());
}


leeOmegaWallFunctionFvPatchScalarField::
leeOmegaWallFunctionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchField<scalar>(p, iF, dict),
    kn_(roughWall::readKn(dict)),
    beta1_(dict.getOrDefault<scalar>("beta1", 0.075)),
    wallCoeffs_(dict)
{
    roughWall::checkWallPatch(patch());

    // apply zero-gradient condition on start-up
    this->operator==(patchInternalField());
}


leeOmegaWallFunctionFvPatchScalarField::
leeOmegaWallFunctionFvPatchScalarField
(
    const leeOmegaWallFunctionFvPatchScalarField& owfpsf
)
:
    leeOmegaWallFunctionFvPatchScalarField(owfpsf, owfpsf.internalField())
{}


leeOmegaWallFunctionFvPatchScalarField::
leeOmegaWallFunctionFvPatchScalarField
(
    const leeOmegaWallFunctionFvPatchScalarField& owfpsf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchField<scalar>(owfpsf, iF),
    kn_(owfpsf.kn_),
    beta1_(owfpsf.beta1_),
    wallCoeffs_(owfpsf.wallCoeffs_)
{
    roughWall::checkWallPatch(patch());
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void leeOmegaWallFunctionFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    const turbulenceModel& turbModel = roughWall::turbulence(*this);

    scalarField newOmegaValues(this->patchInternalField());

    const label patchi = patch().index();

    // Cmu (= betaStar) and kappa: wall-function coefficients of this
    // condition (keywords Cmu, kappa; defaults 0.09, 0.41)
    const scalar sqrtBetaStar = sqrt(wallCoeffs_.Cmu());
    const scalar kappa = wallCoeffs_.kappa();

    // first cell centre distance to wall patch
    const scalarField& y = turbModel.y()[patchi];

    // fluid kinematic viscosity
    const tmp<scalarField> tnuw = turbModel.nu(patchi);
    const scalarField& nuw = tnuw();

    // friction velocity
    const tmp<scalarField> tutauw =
        roughWall::frictionVelocity(turbModel, patchi);
    const scalarField& utauw = tutauw();

    // Set omega
    forAll(utauw, facei)
    {
        const scalar utau = utauw[facei];
        // roughness Reynolds number
        const scalar knPlus = kn_*utau/nuw[facei];

        // modified hydrodynamic roughness
        const scalar d0Tilde = roughWall::d0Tilde(kn_, knPlus);

        // omega value on face, Lee (2018): average over [0, y] of the
        // rough log-layer solution utau/(sqrt(betaStar) kappa (y + d0))
        newOmegaValues[facei] = min
        (
            utau*Foam::log(1 + y[facei]/(d0Tilde + SMALL))
           /(sqrtBetaStar*kappa*y[facei]),
            6*nuw[facei]/(beta1_*sqr(y[facei]))
        );
    }
    this->operator==(newOmegaValues);

    fixedValueFvPatchField<scalar>::updateCoeffs();
}


void leeOmegaWallFunctionFvPatchScalarField::write(Ostream& os) const
{
    fvPatchField<scalar>::write(os);
    writeLocalEntries(os);
    fvPatchField<scalar>::writeValueEntry(os);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makePatchTypeField
(
    fvPatchScalarField,
    leeOmegaWallFunctionFvPatchScalarField
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
