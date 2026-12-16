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

#include "knoppkWallFunctionFvPatchScalarField.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "roughWallFunctionTools.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

void knoppkWallFunctionFvPatchScalarField::writeLocalEntries(Ostream& os)
const
{
    os.writeEntry("kn", kn_);
    wallCoeffs_.writeEntries(os);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

knoppkWallFunctionFvPatchScalarField::
knoppkWallFunctionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchField<scalar>(p, iF),
    kn_(1e-6),
    wallCoeffs_()
{
    roughWall::checkWallPatch(patch());
}


knoppkWallFunctionFvPatchScalarField::
knoppkWallFunctionFvPatchScalarField
(
    const knoppkWallFunctionFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchField<scalar>(ptf, p, iF, mapper),
    kn_(ptf.kn_),
    wallCoeffs_(ptf.wallCoeffs_)
{
    roughWall::checkWallPatch(patch());
}


knoppkWallFunctionFvPatchScalarField::
knoppkWallFunctionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchField<scalar>(p, iF, dict),
    kn_(roughWall::readKn(dict)),
    wallCoeffs_(dict)
{
    roughWall::checkWallPatch(patch());

    // apply zero-gradient condition on start-up
    this->operator==(patchInternalField());
}


knoppkWallFunctionFvPatchScalarField::
knoppkWallFunctionFvPatchScalarField
(
    const knoppkWallFunctionFvPatchScalarField& kwfpsf
)
:
    knoppkWallFunctionFvPatchScalarField(kwfpsf, kwfpsf.internalField())
{}


knoppkWallFunctionFvPatchScalarField::
knoppkWallFunctionFvPatchScalarField
(
    const knoppkWallFunctionFvPatchScalarField& kwfpsf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchField<scalar>(kwfpsf, iF),
    kn_(kwfpsf.kn_),
    wallCoeffs_(kwfpsf.wallCoeffs_)
{
    roughWall::checkWallPatch(patch());
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void knoppkWallFunctionFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    const turbulenceModel& turbModel = roughWall::turbulence(*this);

    scalarField newkValues(this->patchInternalField());

    const label patchi = patch().index();

    // Cmu (= betaStar): wall-function coefficient of this condition
    // (keyword Cmu, default 0.09)
    const scalar sqrtBetaStar = sqrt(wallCoeffs_.Cmu());

    const tmp<scalarField> tnuw = turbModel.nu(patchi);
    const scalarField& nuw = tnuw();

    // friction velocity
    const tmp<scalarField> tutauw =
        roughWall::frictionVelocity(turbModel, patchi);
    const scalarField& utauw = tutauw();

    // Set k values on patch
    forAll(utauw, facei)
    {
        const scalar utau = utauw[facei];
        // roughness Reynolds number
        const scalar knPlus = kn_*utau/nuw[facei];

        // new value for k on patch face, Knopp et al. (2009)
        newkValues[facei] = min(scalar(1), knPlus/90)*sqr(utau)/sqrtBetaStar;
    }
    this->operator==(newkValues);

    fixedValueFvPatchField<scalar>::updateCoeffs();
}


void knoppkWallFunctionFvPatchScalarField::write(Ostream& os) const
{
    fvPatchField<scalar>::write(os);
    writeLocalEntries(os);
    fvPatchField<scalar>::writeValueEntry(os);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makePatchTypeField
(
    fvPatchScalarField,
    knoppkWallFunctionFvPatchScalarField
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
