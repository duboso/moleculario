/* A refusal by the nomenclature rules: a name that does not describe a valid structure, or a
   structure that needs a rule not implemented. Any other exception is a defect in the code: it
   is never taken for a refusal, so that it is not hidden behind a missing name. `structures`: those that a
   refused name fits, when it is refused for fitting more than one. */
export class NomenclatureError extends Error {
  constructor(message, structures = []) {
    super(message);
    this.name = 'NomenclatureError';
    this.structures = structures;
  }
}

/* For a catch block that handles refusals: anything else is thrown again. */
export function rethrowUnlessRefusal(error) {
  if (!(error instanceof NomenclatureError)) throw error;
}
