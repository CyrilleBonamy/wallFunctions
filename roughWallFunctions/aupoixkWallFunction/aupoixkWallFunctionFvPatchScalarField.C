/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2026 LEGI
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "aupoixkWallFunctionFvPatchScalarField.H"
#include "turbulenceModel.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "wallFvPatch.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

void aupoixkWallFunctionFvPatchScalarField::checkType()
{
    if (not isA<wallFvPatch>(patch()))
    {
        FatalErrorInFunction
            << "Invalid wall function specification" << nl
            << "    Patch type for patch " << patch().name()
            << " must be wall" << nl
            << "    Current patch type is " << patch().type() << nl << endl
            << abort(FatalError);
    }
}

void aupoixkWallFunctionFvPatchScalarField::writeLocalEntries(Ostream& os)
const
{
    os.writeEntry("kn", kn_);
    os.writeEntry("correlation", correlation_);
    wallCoeffs_.writeEntries(os);
}


scalar aupoixkWallFunctionFvPatchScalarField::wallValuePlus
(
    const scalar knPlus
) const
{
    // Aupoix (2015), Eq. (24) (Nikuradse) or Eq. (25) (Colebrook),
    // multiplied by sqrt(betaStar)
    const scalar ksP = max(knPlus, SMALL);

    scalar arg;
    if (correlation_ == "Nikuradse")
    {
        arg =
            (log(ksP/30)/log(8.0) + 0.5*(1 - tanh(ksP/100)))
           *tanh(ksP/75);
    }
    else
    {
        arg =
            (log(ksP/30)/log(10.0) + 1 - tanh(ksP/125))
           *tanh(ksP/125);
    }

    return max(scalar(0), tanh(arg));
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

aupoixkWallFunctionFvPatchScalarField::
aupoixkWallFunctionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchField<scalar>(p, iF),
    kn_(1e-6),
    correlation_("Nikuradse"),
    wallCoeffs_()
{
    checkType();
}


aupoixkWallFunctionFvPatchScalarField::
aupoixkWallFunctionFvPatchScalarField
(
    const aupoixkWallFunctionFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchField<scalar>(ptf, p, iF, mapper),
    kn_(ptf.kn_),
    correlation_(ptf.correlation_),
    wallCoeffs_(ptf.wallCoeffs_)
{
    checkType();
}


aupoixkWallFunctionFvPatchScalarField::
aupoixkWallFunctionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchField<scalar>(p, iF, dict),
    kn_(dict.get<scalar>("kn")),
    correlation_(dict.getOrDefault<word>("correlation", "Nikuradse")),
    wallCoeffs_(dict)
{
    if (correlation_ != "Nikuradse" && correlation_ != "Colebrook")
    {
        FatalIOErrorInFunction(dict)
            << "Unknown correlation " << correlation_ << nl
            << "    Valid correlations: (Nikuradse Colebrook)" << nl
            << exit(FatalIOError);
    }

    if (kn_ < 0)
    {
        FatalIOErrorInFunction(dict)
            << "Roughness height kn must be non-negative, current value: "
            << kn_ << nl
            << exit(FatalIOError);
    }

    checkType();

    // apply zero-gradient condition on start-up
    this->operator==(patchInternalField());
}


aupoixkWallFunctionFvPatchScalarField::
aupoixkWallFunctionFvPatchScalarField
(
    const aupoixkWallFunctionFvPatchScalarField& kwfpsf
)
:
    aupoixkWallFunctionFvPatchScalarField(kwfpsf, kwfpsf.internalField())
{}


aupoixkWallFunctionFvPatchScalarField::
aupoixkWallFunctionFvPatchScalarField
(
    const aupoixkWallFunctionFvPatchScalarField& kwfpsf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchField<scalar>(kwfpsf, iF),
    kn_(kwfpsf.kn_),
    correlation_(kwfpsf.correlation_),
    wallCoeffs_(kwfpsf.wallCoeffs_)
{
    checkType();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //


void aupoixkWallFunctionFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    const turbulenceModel& turbModel = db().lookupObject<turbulenceModel>
    (
        IOobject::groupName
        (
            turbulenceModel::propertiesName,
            internalField().group()
        )
    );

    scalarField newkValues(this->patchInternalField());

    const label patchi = patch().index();

    // Cmu (= betaStar): wall-function coefficient of this condition
    // (keyword Cmu, default 0.09)
    const scalar sqrtBetaStar = sqrt(wallCoeffs_.Cmu());

    const tmp<scalarField> tnuw = turbModel.nu(patchi);
    const scalarField& nuw = tnuw();

    const tmp<scalarField> tnutw = turbModel.nut(patchi);
    const scalarField& nutw = tnutw();

    const fvPatchVectorField& Uw = turbModel.U().boundaryField()[patchi];

    const scalarField magGradUw(mag(Uw.snGrad()));

    // Set k values on patch
    forAll(nutw, facei)
    {
        // friction velocity
        scalar utau = max(1.0e-6, sqrt((nutw[facei] + nuw[facei])*
                      magGradUw[facei]));
        // roughness Reynolds number
        scalar knPlus = kn_*utau/nuw[facei];

        // new value for k on patch face, Aupoix (2015)
        newkValues[facei] = wallValuePlus(knPlus)*sqr(utau)/sqrtBetaStar;
    }
    this->operator==(newkValues);

    fixedValueFvPatchField<scalar>::updateCoeffs();
}


void aupoixkWallFunctionFvPatchScalarField::write(Ostream& os) const
{
    writeLocalEntries(os);
    fixedValueFvPatchField<scalar>::write(os);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makePatchTypeField
(
    fvPatchScalarField,
    aupoixkWallFunctionFvPatchScalarField
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
