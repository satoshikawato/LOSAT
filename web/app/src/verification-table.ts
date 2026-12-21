// The support table (build/verification.ts makes it, as the module `virtual:losat-verification`), in a module of its
// own: the page loads it after its first code (composition.ts), and its chunk takes this file's name. A virtual
// module's chunk name would start with "_virtual_", and a host may keep names with a leading underscore for itself.
export { VERIFICATION_TABLE } from 'virtual:losat-verification';
