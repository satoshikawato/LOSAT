// A test double of the Engine worker: it writes the run outputs that the page asks for
// through RunOutputWriter, from its own thread, posting each message back to the page for the real Data worker.
import { RunOutputWriter } from 'losat';
import type { OutputStream, RunOutputMessage, RunOutputSink } from 'losat/ports';
import type { EngineDoubleCommand, EngineDoubleReply } from './protocol';

const scope = self as unknown as {
  postMessage(message: EngineDoubleReply, transfer?: Transferable[]): void;
  onmessage: ((event: MessageEvent<EngineDoubleCommand>) => void) | null;
};

const writers = new Map<number, { readonly writer: RunOutputWriter; readonly output: RunOutputSink }>();
let nextWriter = 0;

scope.onmessage = (event) => {
  const command = event.data;
  try {
    if (command.type === 'open') {
      const id = ++nextWriter;
      const output: RunOutputSink = {
        postMessage: (message, transfer) => scope.postMessage({ type: 'output', writer: id, message }, transfer),
      };
      writers.set(id, { writer: new RunOutputWriter(output), output });
      scope.postMessage({ id: command.id, ok: true, value: id });
      return;
    }
    const entry = writers.get(command.writer);
    if (entry === undefined) throw new Error(`unknown writer ${command.writer}`);
    if (command.type === 'write') entry.writer.write(command.stream as OutputStream, command.bytes);
    else if (command.type === 'end') entry.writer.end();
    else entry.output.postMessage(command.message as RunOutputMessage, []);
    scope.postMessage({ id: command.id, ok: true });
  } catch (error) {
    const failure = error instanceof Error ? error : new Error(String(error));
    scope.postMessage({ id: command.id, ok: false, name: failure.name, message: failure.message });
  }
};
