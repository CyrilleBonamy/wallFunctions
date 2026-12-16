/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2011-2016 OpenFOAM Foundation
     \\/     M anipulation  | Copyright (C) 2021-2026 CNRS, UGA, Grenoble INP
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

#include "fuhrmanOmegaWallFunctionFvPatchScalarField.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "roughWallFunctionTools.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

void fuhrmanOmegaWallFunctionFvPatchScalarField::writeLocalEntries(Ostream& os)
const
{
    os.writeEntry("kn", kn_);
    os.writeEntryIfDifferent<scalar>("kr1", 200, kr1_);
    os.writeEntryIfDifferent<scalar>("kr2", 100, kr2_);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

fuhrmanOmegaWallFunctionFvPatchScalarField::
fuhrmanOmegaWallFunctionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchField<scalar>(p, iF),
    kn_(1e-6),
    kr1_(200e0),
    kr2_(100e0)
{
    roughWall::checkWallPatch(patch());
}


fuhrmanOmegaWallFunctionFvPatchScalarField::
fuhrmanOmegaWallFunctionFvPatchScalarField
(
    const fuhrmanOmegaWallFunctionFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchField<scalar>(ptf, p, iF, mapper),
    kn_(ptf.kn_),
    kr1_(ptf.kr1_),
    kr2_(ptf.kr2_)
{
    roughWall::checkWallPatch(patch());
}


fuhrmanOmegaWallFunctionFvPatchScalarField::
fuhrmanOmegaWallFunctionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchField<scalar>(p, iF, dict),
    kn_(roughWall::readKn(dict)),
    kr1_(dict.getOrDefault<scalar>("kr1", 200e0)),
    kr2_(dict.getOrDefault<scalar>("kr2", 100e0))
{
    roughWall::checkWallPatch(patch());

    // apply zero-gradient condition on start-up
    this->operator==(patchInternalField());
}


fuhrmanOmegaWallFunctionFvPatchScalarField::
fuhrmanOmegaWallFunctionFvPatchScalarField
(
    const fuhrmanOmegaWallFunctionFvPatchScalarField& owfpsf
)
:
    fuhrmanOmegaWallFunctionFvPatchScalarField(owfpsf, owfpsf.internalField())
{}


fuhrmanOmegaWallFunctionFvPatchScalarField::
fuhrmanOmegaWallFunctionFvPatchScalarField
(
    const fuhrmanOmegaWallFunctionFvPatchScalarField& owfpsf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchField<scalar>(owfpsf, iF),
    kn_(owfpsf.kn_),
    kr1_(owfpsf.kr1_),
    kr2_(owfpsf.kr2_)
{
    roughWall::checkWallPatch(patch());
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void fuhrmanOmegaWallFunctionFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    const turbulenceModel& turbModel = roughWall::turbulence(*this);

    scalarField newOmegaValues(this->patchInternalField());

    const label patchi = patch().index();

    const tmp<scalarField> tnuw = turbModel.nu(patchi);
    const scalarField& nuw = tnuw();

    // friction velocity
    const tmp<scalarField> tutauw =
        roughWall::frictionVelocity(turbModel, patchi);
    const scalarField& utauw = tutauw();

    // The roughness Reynolds number is floored because both branches of
    // S_R divide by it; the two correlations diverge as ks+ -> 0, so the
    // floor only keeps the value finite for kn = 0 (smooth wall).
    const scalar knplusMin = 1e-6;

    // Set omega
    forAll(utauw, facei)
    {
        const scalar utau = utauw[facei];
        const scalar knplus = max(kn_*utau/nuw[facei], knplusMin);
        const scalar SRsmooth = sqr(kr1_/knplus);
        const scalar SR =
            knplus <= 5
          ? SRsmooth
          : kr2_/knplus + (SRsmooth - kr2_/knplus)*exp(5 - knplus);

        newOmegaValues[facei] = sqr(utau)*SR/nuw[facei];
    }
    this->operator==(newOmegaValues);

    fixedValueFvPatchField<scalar>::updateCoeffs();
}


void fuhrmanOmegaWallFunctionFvPatchScalarField::write(Ostream& os) const
{
    fvPatchField<scalar>::write(os);
    writeLocalEntries(os);
    fvPatchField<scalar>::writeValueEntry(os);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makePatchTypeField
(
    fvPatchScalarField,
    fuhrmanOmegaWallFunctionFvPatchScalarField
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
